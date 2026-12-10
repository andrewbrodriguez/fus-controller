"""The online dose engine and the delivery table behind the NewScopeTool readout (``fus.online``, ``fus.replay``).

Mostly synthetic and fast. Checks that touch the real data are skipped when the data is not on this
machine: the zip (``data/acoustic/US_Data.zip``), the frozen draws and the committed Stage 0 CSVs.
"""

import re
import copy
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import fus  # noqa: F401
from fus import online, replay

extract_mod = sys.modules["fus.extract"]
ROOT = Path(__file__).resolve().parents[1]
FROZEN = ROOT / "burst_ml/results/external_m7_m8"
HAVE_ZIP = (ROOT / "data/acoustic/US_Data.zip").exists()
F0 = 837e3
DF = 19.0735


# ---------------------------------------------------------------------------
# synthetic data
# ---------------------------------------------------------------------------


def _axis(n=7900):
    """Frequency axis 1.60-1.75 MHz, 19.07 Hz apart: holds the 2nd harmonic (1.674 MHz) and the wideband window."""
    return 1.60e6 + DF * np.arange(n)


def _recording(n_bursts=12, n_baseline=5, seed=0, scale=1.0):
    freq = _axis()
    spectra = scale * np.random.default_rng(seed).uniform(1.0, 2.0, (n_bursts, freq.size))
    spectra[n_baseline:] *= np.linspace(1.0, 3.0, n_bursts - n_baseline)[:, None]  # sonicating bursts louder
    return extract_mod.Recording(
        path=Path("Mouse_Cntr_99_Target1.mat"), spectra=spectra, freq_axis=freq,
        sample_rate_hz=5e6, carrier_hz=F0, prf_hz=1.0, n_baseline=n_baseline,
        harmonic_goal=None, current_harmonic_goal=None, programmed_bursts=None,
        control_gain=None, drive_voltage=None, raw=None)


def _session(bursts=(10, 8, 12), n_baseline=5, seed=3, spare=6):
    """NewScopeTool's `parameters` for a session: NMPREs only holds the first target's baseline."""
    rng = np.random.default_rng(seed)
    f = _axis()
    total = sum(bursts)
    nms = np.zeros((f.size, total + spare))
    ssn = np.zeros(total + spare)
    bn = np.zeros(total + spare)
    j = 0
    for k, m in enumerate(bursts, start=1):
        for b in range(1, m + 1):
            nms[:, j] = rng.uniform(1.0, 2.0, f.size) * (1.0 + 0.2 * b)
            ssn[j], bn[j] = k, b
            j += 1
    pre = rng.uniform(1.0, 2.0, (f.size, n_baseline))
    return dict(NMs=nms, NMPREs=pre, NMpresonication_N=n_baseline, f=f, f_0=F0,
                Sub_Sonication_Index=ssn, Burst_Number=bn)


def _target_columns(P, k):
    return np.flatnonzero(P["Sub_Sonication_Index"] == k)


def _expected_dose(P, k, B=None):
    """Dose of target k computed straight from the definition."""
    w = online.window_indices(P["f"], P["f_0"])
    if B is None:
        B = P["NMPREs"][w][:, : P["NMpresonication_N"]].sum(axis=0).mean()
    cols = _target_columns(P, k)
    return (5 + P["NMs"][w][:, cols].sum() / B) / 1e4


# ---------------------------------------------------------------------------
# the dose definition
# ---------------------------------------------------------------------------


def test_recording_dose_matches_extract(monkeypatch):
    rec = _recording()
    monkeypatch.setattr(extract_mod, "load_recording", lambda path: rec)
    want = extract_mod.extract("unused.mat").to_dict()["cum_2nd_harmonic_xlsx"]
    got = online.recording_dose(rec.spectra, rec.freq_axis, rec.carrier_hz, rec.n_baseline)
    assert got == pytest.approx(want, rel=1e-12)
    assert 0 < got < 1


def test_dose_is_the_baseline_count_plus_normalised_bursts_over_1e4():
    rec = _recording(n_bursts=9)
    w = online.window_indices(rec.freq_axis, F0)
    assert len(w) == 41 and abs(rec.freq_axis[w[20]] - 2 * F0) <= DF / 2
    a = rec.spectra[:, w].sum(axis=1)
    b = a[:5].mean()
    assert online.recording_dose(rec.spectra, rec.freq_axis, F0) == pytest.approx((5 + a[5:].sum() / b) / 1e4)


@pytest.mark.parametrize("gain", [0.1, 7.3, 1e3])
def test_dose_ignores_a_common_gain(gain):
    rec, big = _recording(), _recording(scale=gain)
    assert (online.recording_dose(big.spectra, big.freq_axis, F0)
            == pytest.approx(online.recording_dose(rec.spectra, rec.freq_axis, F0), rel=1e-12))


def test_run_dose_is_nan_during_baseline_and_grows_after():
    rec = _recording()
    w = online.window_indices(rec.freq_axis, F0)
    run = online.RunDose()
    doses = [run.add(rec.spectra[k, w]) for k in range(rec.spectra.shape[0])]
    assert all(math.isnan(d) for d in doses[:4]) and math.isnan(doses[4]) is False  # baseline done at burst 5
    assert all(b > a for a, b in zip(doses[4:], doses[5:]))


def test_run_dose_skips_and_counts_unusable_bursts():
    rec = _recording()
    w = online.window_indices(rec.freq_axis, F0)
    clean = online.RunDose()
    for k in range(12):
        clean.add(rec.spectra[k, w])
    bad = online.RunDose()
    for k in range(12):
        band = rec.spectra[k, w].copy()
        if k in (7, 9):
            band[3] = np.nan
        if k == 8:
            band[:] = 0.0
        bad.add(band)
    assert bad.n_skipped == 3 and clean.n_skipped == 0
    assert bad.dose < clean.dose
    assert np.isfinite(bad.dose)


def test_run_dose_with_no_usable_baseline_is_nan_not_an_error():
    run = online.RunDose()
    for _ in range(8):
        run.add(np.full(41, np.nan))
    assert math.isnan(run.dose)


def test_preset_baseline_gives_the_own_baseline_dose_when_it_is_the_same_number():
    rec = _recording()
    w = online.window_indices(rec.freq_axis, F0)
    own = online.recording_dose(rec.spectra, rec.freq_axis, F0)
    b = rec.spectra[:5][:, w].sum(axis=1).mean()
    assert online.recording_dose(rec.spectra, rec.freq_axis, F0, baseline=b) == pytest.approx(own, rel=1e-12)
    assert online.recording_dose(rec.spectra, rec.freq_axis, F0, baseline=2 * b) < own


def test_window_follows_the_carrier_not_the_array_position():
    f = _axis()
    i = int(np.argmin(np.abs(f - 2 * F0)))
    assert online.window_indices(f, F0)[20] == i
    assert online.window_indices(f, F0 * 1.001)[20] == int(np.argmin(np.abs(f - 2 * F0 * 1.001)))


# ---------------------------------------------------------------------------
# the live engine
# ---------------------------------------------------------------------------


def _run(P, steps):
    """Feed the engine at the given `big` values; NMPREs is zeroed once the first target is over."""
    eng = online.SessionEngine()
    first_end = int(_target_columns(P, 1).max()) + 1
    for big in steps:
        Q = dict(P)
        if big > first_end:
            Q["NMPREs"] = np.zeros_like(P["NMPREs"])
        eng.update(Q, big)
    return eng


def test_engine_reproduces_each_targets_dose_from_the_first_targets_baseline():
    P = _session()
    total = int(P["Sub_Sonication_Index"].astype(bool).sum())
    eng = _run(P, range(1, total + 1))
    for k in (1, 2, 3):
        assert eng.dose(k) == pytest.approx(_expected_dose(P, k), rel=1e-12)
        assert eng.n_bursts(k) == len(_target_columns(P, k)) and eng.n_skipped(k) == 0
    assert eng.targets == [1, 2, 3]


def test_engine_catches_up_when_calls_are_skipped():
    P = _session()
    total = int(P["Sub_Sonication_Index"].astype(bool).sum())
    every = _run(P, range(1, total + 1))
    sparse = _run(P, [3, 11, 12, 30])
    for k in (1, 2, 3):
        assert sparse.dose(k) == pytest.approx(every.dose(k), rel=1e-12)


def test_engine_keeps_the_baseline_after_nmpres_is_zeroed_but_cannot_start_without_it():
    P = _session()
    total = int(P["Sub_Sonication_Index"].astype(bool).sum())
    first_end = int(_target_columns(P, 1).max()) + 1
    early = online.SessionEngine()
    early.update(P, 4)                                   # open during target 1: B captured
    gone = dict(P, NMPREs=np.zeros_like(P["NMPREs"]))
    early.update(gone, total)                            # target 1 ends, NMPREs zeroed, the engine carries on
    assert early.dose(3) == pytest.approx(_expected_dose(P, 3), rel=1e-12)
    late = online.SessionEngine()
    late.update(gone, total)                             # opened after target 1: nothing to normalise by
    assert math.isnan(late.dose(2)) and late.n_bursts(2) == 0 and first_end < total
    late.update(P, total)                                # the baseline reappears (e.g. state restored): everything fills in
    assert late.dose(2) == pytest.approx(_expected_dose(P, 2), rel=1e-12)


def test_engine_needs_three_usable_baseline_bursts():
    P = _session()
    P["NMpresonication_N"] = 2
    eng = online.SessionEngine()
    eng.update(P, 12)
    assert math.isnan(eng.dose(1))
    P["NMpresonication_N"] = 5
    P["NMPREs"][:, [0, 1, 2]] = np.nan                   # two usable bursts left
    eng = online.SessionEngine()
    eng.update(P, 12)
    assert math.isnan(eng.dose(1))
    P["NMPREs"][:, 2] = 1.5                              # three usable
    eng.update(P, 12)
    assert np.isfinite(eng.dose(1))


def test_engine_replaces_everything_for_a_new_run():
    P = _session()
    total = int(P["Sub_Sonication_Index"].astype(bool).sum())
    eng = online.SessionEngine()
    eng.update(P, total)
    before = eng.dose(2)
    Q = _session(bursts=(7, 9), seed=11)                 # a new mouse: different baseline, bursts restart
    Q["NMPREs"] = Q["NMPREs"] * 2.0
    eng.update(Q, 16)
    assert eng.targets == [1, 2]
    assert eng.dose(2) == pytest.approx(_expected_dose(Q, 2), rel=1e-12) and eng.dose(2) != before


def test_engine_rebuilds_when_burst_count_goes_backwards_and_restarts_a_rerun_target():
    P = _session()
    total = int(P["Sub_Sonication_Index"].astype(bool).sum())
    eng = online.SessionEngine()
    eng.update(P, total)
    want = eng.dose(3)
    eng.update(P, 12)                                    # fewer bursts than seen: rebuild from the columns
    assert eng.targets == [1, 2] and math.isnan(eng.dose(3)) and eng.last_big == 12
    eng.update(P, total)
    assert eng.dose(3) == pytest.approx(want, rel=1e-12)
    # target 2 fired again: its Burst_Number restarts at 1 while the index stays 2
    R = copy.deepcopy(P)
    cols = _target_columns(R, 2)
    extra = total
    R["Sub_Sonication_Index"][extra] = 2
    R["Burst_Number"][extra] = 1
    R["NMs"][:, extra] = R["NMs"][:, cols[0]]
    eng.update(R, extra + 1)
    w = online.window_indices(R["f"], F0)
    B = R["NMPREs"][w].sum(axis=0).mean()
    assert eng.dose(2) == pytest.approx((5 + R["NMs"][w, extra].sum() / B) / 1e4, rel=1e-12)
    assert eng.n_bursts(2) == 1


def test_engine_skips_and_counts_bad_bursts_and_never_raises():
    P = _session()
    cols = _target_columns(P, 2)
    P["NMs"][:, cols[1]] = np.nan
    P["NMs"][:, cols[3]] = 0.0
    eng = online.SessionEngine()
    eng.update(P, int(P["Sub_Sonication_Index"].astype(bool).sum()))
    assert eng.n_skipped(2) == 2 and eng.n_bursts(2) == len(cols)
    assert np.isfinite(eng.dose(2))
    assert math.isnan(eng.dose(9)) and eng.n_bursts(9) == 0


def test_engine_does_not_modify_what_it_reads():
    P = _session()
    before = copy.deepcopy(P)
    eng = online.SessionEngine()
    eng.update(P, 20)
    for k in P:
        assert np.array_equal(np.asarray(P[k]), np.asarray(before[k]), equal_nan=True), k


def test_engine_clamps_an_overlong_burst_index():
    P = _session()
    eng = online.SessionEngine()
    eng.update(P, 10_000)
    assert eng.last_big == P["NMs"].shape[1]
    assert np.isfinite(eng.dose(1))


def test_engine_restarts_when_the_carrier_changes():
    P = _session()
    eng = online.SessionEngine()
    eng.update(P, 20)
    Q = dict(P, f_0=F0 * 1.02)
    eng.update(Q, 20)
    assert eng.f0_used == F0 * 1.02 and eng.last_big == 20


# ---------------------------------------------------------------------------
# settings guard
# ---------------------------------------------------------------------------

REQ = {"f0_hz": 837000.0, "f0_rel_tol": 0.01, "df_hz": 19.0735, "df_rel_tol": 0.01,
       "min_baseline_bursts": 3, "interleave_low": 0.0}


def test_settings_guard():
    ok = online.Settings(837e3, 19.0735, 5)
    assert online.check_settings(ok, REQ) == []
    assert online.check_settings(online.Settings(837e3 * 1.02, 19.0735, 5), REQ)
    assert online.check_settings(online.Settings(837e3, 19.0735 * 1.02, 5), REQ)
    assert online.check_settings(online.Settings(837e3, 19.0735, 2), REQ)
    assert online.check_settings(online.Settings(837e3, 19.0735, 5, interleave_low=0.1), REQ)
    assert online.check_settings(online.Settings(837e3 * 1.005, 19.0735 * 0.995, 3), REQ) == []


# ---------------------------------------------------------------------------
# the table
# ---------------------------------------------------------------------------

needs_models = pytest.mark.skipif(not online.MODELS_JSON.exists(), reason="matlab/delivery_models.json not built")


@pytest.fixture(scope="module")
def models():
    return online.DeliveryModels.load()


@needs_models
def test_table_schema_and_shape(models):
    assert models.names == ["M3a", "M2"]
    assert models.doc["schema"] == 1 and models.doc["n_nominal"] == 15085
    assert models.grid.shape == (200,) and np.all(np.diff(models.grid) > 0)
    lo, hi = models.dose_range
    assert models.grid[0] == pytest.approx(math.log(lo)) and models.grid[-1] == pytest.approx(math.log(hi))
    assert (lo, hi) == pytest.approx((0.3422, 3.3316), abs=1e-4)
    assert models.doc["requires"]["f0_hz"] == 837000.0 and models.doc["dose"]["half_window_bins"] == 20
    for name in models.names:
        t = models._tables[name]
        assert t.shape == (200, 5) and np.isfinite(t).all()
        assert (t >= 0).all() and (t <= 1).all()
        assert (np.diff(t, axis=1) >= 0).all(), "quantiles must not cross"
        assert (np.diff(t[:, 2]) > 0).all(), "median rises with dose"
        assert (np.diff(t[:, 0]) >= -1e-3).all() and (np.diff(t[:, 4]) >= -1e-3).all()
    assert (models._tables["M3a"][:, 4] - models._tables["M3a"][:, 0]).mean() > (
        models._tables["M2"][:, 4] - models._tables["M2"][:, 0]).mean()  # the mouse offset widens the band


@needs_models
def test_predict_statuses_and_interpolation(models):
    lo, hi = models.dose_range
    assert models.predict("M3a", float("nan")).status == "no_dose"
    assert models.predict("M3a", 0.0).status == "no_dose"
    assert models.predict("M3a", lo * 0.99).status == "below_range"
    assert models.predict("M3a", hi * 1.01).status == "above_range"
    assert models.predict("M3a", lo).ok and models.predict("M3a", hi).ok
    with pytest.raises(KeyError):
        models.predict("M9", 1.0)
    i = 77
    node = models.predict("M3a", math.exp(models.grid[i]))
    assert node.q == pytest.approx(tuple(models._tables["M3a"][i]), abs=1e-12)
    mid = models.predict("M3a", math.exp((models.grid[i] + models.grid[i + 1]) / 2))
    assert mid.q == pytest.approx(tuple((models._tables["M3a"][i] + models._tables["M3a"][i + 1]) / 2), abs=1e-12)
    assert list(mid.q) == sorted(mid.q)


@needs_models
def test_the_documented_example(models):
    p = models.predict("M3a", 1.192)           # Mouse 7 target 1 in the spec's example
    q = p.percent()
    assert q[2] == pytest.approx(25.5, abs=0.5)
    # the words are fixed; the numbers are the table's, rounded as the readout rounds them (a Monte-Carlo table can move a
    # median across a rounding boundary, 25.49 vs 25.51, so the numbers are compared with a tolerance, not as text)
    m = re.fullmatch(r"(\d+(?:\.\d)?)% GFP\+  \(50%: (\d+(?:\.\d)?)-(\d+(?:\.\d)?)%, 90%: (\d+(?:\.\d)?)-(\d+(?:\.\d)?)%\)",
                     online.percent_text(p))
    assert m, online.percent_text(p)
    assert [float(x) for x in m.groups()] == pytest.approx([q[2], q[1], q[3], q[0], q[4]], abs=0.5)
    assert "outside the range" in online.percent_text(models.predict("M3a", 9.0))
    assert online.percent_text(models.predict("M3a", float("nan"))) == "no dose yet"


@needs_models
@pytest.mark.skipif(not (FROZEN / "predictions.csv").exists(), reason="frozen predictions not on this machine")
def test_table_reproduces_the_frozen_predictions(models):
    pred = pd.read_csv(FROZEN / "predictions.csv")
    for name, key, worst, rms in (("M3a", "m3a", 0.5, 0.2), ("M2", "m2", 6.0, 1.5)):
        rows = pred[pred["model"] == key]
        assert len(rows) == 12
        d = np.array([np.array(models.predict(name, r.dose).percent())
                      - 100 * np.array([r.q05, r.q25, r.pred_median, r.q75, r.q95]) for r in rows.itertuples()])
        assert np.abs(d).max() <= worst, (name, np.abs(d).max())
        assert np.sqrt((d ** 2).mean()) <= rms, (name, np.sqrt((d ** 2).mean()))


@needs_models
def test_recorded_test_numbers_are_the_documented_ones(models):
    m3a, m2 = (models.doc["models"][k]["test_mice_7_8"] for k in ("M3a", "M2"))
    assert (m3a["rmse_points"], m3a["median_width90_points"]) == pytest.approx((10.8, 62.2), abs=0.05)
    assert (m2["rmse_points"], m2["median_width90_points"]) == pytest.approx((10.7, 54.7), abs=0.05)
    assert (m3a["inside_90"], m3a["inside_50"], m3a["n_targets"]) == (12, 7, 12)
    assert (m2["inside_90"], m2["inside_50"]) == (12, 7)
    assert any("17 points" in s for s in models.doc["limits"])


@needs_models
def test_relative_readout(models):
    r = models.relative("M3a", 1.0, 1.0)
    assert (r.ratio_median, r.ratio_lo, r.ratio_hi) == pytest.approx((1.0, 1.0, 1.0))
    up, down = models.relative("M3a", 2.0, 1.0), models.relative("M3a", 0.5, 1.0)
    assert up.ratio_lo <= up.ratio_median <= up.ratio_hi and up.ratio_lo > 1
    assert down.ratio_lo <= down.ratio_median <= down.ratio_hi and down.ratio_hi < 1
    assert up.ratio_median == pytest.approx(2.0 ** models.doc["models"]["M3a"]["slope_quantiles"]["values"][1])
    assert models.relative("M2", 2.0, 1.0) is None
    assert models.relative("M3a", 5.0, 1.0) is None and models.relative("M3a", 1.0, float("nan")) is None


@needs_models
def test_source_hashes_match_the_frozen_draws(models):
    for key, name in (("m3a", "M3a"), ("m2", "M2")):
        src = models.doc["models"][name]["source"]
        path = ROOT / src["samples"]
        if not path.exists():
            pytest.skip("frozen draws not on this machine")
        assert hashlib.sha256(path.read_bytes()).hexdigest() == src["sha256"] == src["sha256_in_provenance"]


@needs_models
def test_exporter_output_parses_and_has_the_committed_layout():
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        import export_delivery_models as ex
    finally:
        sys.path.pop(0)
    if not (FROZEN / "frozen/samples_m3a.npz").exists():
        pytest.skip("frozen draws not on this machine")
    doc = ex.build(grid_n=12, replicates=100)
    parsed = json.loads(ex.dump(doc))
    committed = json.loads(online.MODELS_JSON.read_text())
    assert list(parsed) == list(committed)
    assert list(parsed["models"]["M3a"]) == list(committed["models"]["M3a"])
    assert np.asarray(parsed["models"]["M3a"]["table"]).shape == (12, 5)
    assert parsed["dose"] == committed["dose"] and parsed["requires"] == committed["requires"]
    with pytest.raises(ValueError):
        ex.dump({"x": float("nan")})


# ---------------------------------------------------------------------------
# replay stream
# ---------------------------------------------------------------------------


def _fake_recording(mouse=99, name="Target1", n_bursts=14, n_baseline=5, seed=0, position=1, scale=1.0):
    rng = np.random.default_rng(seed)
    f = _axis()
    i0 = int(np.argmin(np.abs(f - 2 * F0)))
    band = scale * rng.uniform(1.0, 2.0, (n_bursts, 2 * replay.CACHE_HALF_BINS + 1))
    band[n_baseline:] *= np.linspace(1.0, 2.5, n_bursts - n_baseline)[:, None]
    wb = rng.uniform(1.0, 2.0, (n_bursts, 121))
    wbc = rng.uniform(0.0, 0.2, n_bursts)
    return replay.ReplayRecording(
        mouse=mouse, recording=name, position=position, f0_hz=F0, df_hz=DF, sample_rate_hz=5e6, n_freq=131072,
        prf_hz=1.0, n_baseline=n_baseline, n_bursts=n_bursts, band=band,
        band_freq=f[i0 - replay.CACHE_HALF_BINS:i0 + replay.CACHE_HALF_BINS + 1], wb_band=wb,
        volt=np.linspace(0.05, 0.1, n_bursts), hh=np.zeros(n_bursts), wb_ctrl=wbc, goal_lo=0.7, goal_hi=0.8,
        goal_end_lo=0.7, goal_end_hi=0.8, interlock=False, wb_thresh=0.1, fdivider_log10=0.0, tracktime=1.0,
        meta={})


def test_replay_struct_has_only_sonicating_bursts_and_the_first_targets_baseline():
    recs = [_fake_recording(name=f"Target{k}", seed=k, position=k) for k in (1, 2, 3)]
    s = replay.build_struct(recs)
    assert s.NMs.shape[1] == 3 * 9 and s.NMPREs.shape[1] == 5
    assert list(s.Sub_Sonication_Index[:10]) == [1] * 9 + [2]
    assert list(s.Burst_Number[:3]) == [1, 2, 3] and s.n_ssn == 3
    assert np.array_equal(s.NMPREs, recs[0].band[:5].T)
    assert s.ssn_target_dose[2] == pytest.approx(replay._training_dose(recs[1]), rel=1e-12)


def test_replay_parameters_zero_the_baseline_after_the_first_target_like_the_controller():
    recs = [_fake_recording(name=f"Target{k}", seed=k, position=k) for k in (1, 2)]
    s = replay.build_struct(recs)
    assert np.any(s.parameters(5)["NMPREs"] != 0)
    assert np.all(s.parameters(12)["NMPREs"] == 0)


def test_packets_end_at_the_engine_dose_and_match_the_hand_formula():
    recs = [_fake_recording(name=f"Target{k}", seed=k, position=k, scale=10.0 ** k) for k in (1, 2, 3)]
    s = replay.build_struct(recs)
    pk = replay.packets(s)
    w = online.window_indices(s.f, s.f_0)
    B = s.NMPREs[w].sum(axis=0).mean()
    assert len(pk) == s.NMs.shape[1]
    for k in (1, 2, 3):
        rows = pk[pk.ssn == k]
        hand = (5 + s.NMs[w][:, s.Sub_Sonication_Index == k].sum() / B) / 1e4
        assert rows.dose_k.iloc[-1] == pytest.approx(hand, rel=1e-12)
        assert (np.diff(rows.dose_k.to_numpy()) > 0).all()
        assert rows.n_skipped.iloc[-1] == 0
    assert pk.baseline_B.nunique() == 1 and pk.baseline_B.iloc[0] == pytest.approx(B)


def test_packets_by_target_uses_each_recordings_own_baseline():
    recs = [_fake_recording(name=f"Target{k}", seed=k, position=k, scale=3.0 ** k) for k in (1, 2)]
    own = replay.packets_by_target(recs)
    for k, r in enumerate(recs, start=1):
        assert own[own.ssn == k].dose_k.iloc[-1] == pytest.approx(replay._training_dose(r), rel=1e-12)
        assert own[own.ssn == k].is_baseline.sum() == 5
    # the second recording is 3x louder in every bin, so the first recording's baseline makes its bursts count 3x
    ses = replay.packets(replay.build_struct(recs))
    bursts_own = 1e4 * own[own.ssn == 2].dose_k.iloc[-1] - 5
    bursts_ses = 1e4 * ses[ses.ssn == 2].dose_k.iloc[-1] - 5
    assert bursts_ses == pytest.approx(3 * bursts_own, rel=0.08)


def test_faults():
    recs = [_fake_recording(name=f"Target{k}", seed=k, position=k) for k in (1, 2)]
    s = replay.build_struct(recs)
    base = replay.packets(s).dose_k.iloc[-1]
    assert replay.packets(replay.apply_faults(s, gain=0.1)).dose_k.iloc[-1] == pytest.approx(base, rel=1e-12)
    nan = replay.apply_faults(s, nan_fraction=0.1, seed=2)
    last, clean = replay.packets(nan).groupby("ssn").last(), replay.packets(s).groupby("ssn").last()
    assert np.isfinite(last.dose_k).all() and last.n_skipped.sum() > 0
    hit = last.n_skipped > 0
    assert (last.dose_k[hit] < clean.dose_k[hit]).all() and np.allclose(last.dose_k[~hit], clean.dose_k[~hit])
    dropped = replay.apply_faults(s, drop_fraction=0.1, seed=2)
    assert dropped.NMs.shape[1] < s.NMs.shape[1] and np.isfinite(replay.packets(dropped).dose_k.iloc[-1])
    assert replay.apply_faults(s, settings="wrong-carrier").f_0 == pytest.approx(F0 / 2)
    with pytest.raises(ValueError):
        replay.apply_faults(s, settings="nonsense")
    assert s.NMs.shape[1] == 18 and s.f_0 == F0, "faults work on a copy"


def test_recording_position_follows_the_naming_rule():
    assert replay.recording_position(7, "Target4") == 4
    assert [replay.recording_position(1, n) for n in ("Target1", "Target2", "Target3", "Target2_Repeat", "Target6")] == [1, 1, 1, 2, 6]
    assert replay.recording_position(17, "Target5Repeat") == 6


def test_good_bins_leaves_out_the_harmonic_lines_and_the_fundamental():
    f = np.arange(0.5e6, 3.5e6, 1000.0)
    keep = replay.good_bins(f, F0)
    assert not keep[np.argmin(np.abs(f - 2 * F0))] and not keep[np.argmin(np.abs(f - 1.5 * F0))]
    assert not keep[f <= F0 + 2000].any() and keep[np.argmin(np.abs(f - 2.25 * F0))]


# ---------------------------------------------------------------------------
# real data (skipped without the zip / committed CSVs)
# ---------------------------------------------------------------------------


@pytest.mark.skipif(not HAVE_ZIP, reason="US_Data.zip is not on this machine")
def test_one_real_recording_matches_extract_and_the_committed_dose():
    from fus import archive
    m = archive.find(7, "Target1")
    rec = replay.read_recording(m, cache=False)
    assert (rec.f0_hz, rec.n_baseline, rec.position) == (837000.0, 5, 1)
    assert rec.band.shape == (rec.n_bursts, 241) and rec.band_freq[120] == pytest.approx(2 * rec.f0_hz, abs=rec.df_hz)
    doses = pd.read_csv(ROOT / "results/histology/slices/doses.csv")
    want = float(doses[(doses["mouse"] == 7) & (doses["target"] == 1)]["dose"].iloc[0])
    assert rec.meta["_parity"]["dose_extract"] == pytest.approx(want, rel=1e-12)
    assert rec.meta["_parity"]["dose_engine_raw"] == pytest.approx(want, rel=1e-12)
    assert replay._training_dose(rec) == pytest.approx(want, rel=1e-12)


STAGE0 = ROOT / "results/online_dose"


@pytest.mark.skipif(not (STAGE0 / "parity.csv").exists(), reason="Stage 0 has not been run")
def test_committed_stage0_parity():
    par = pd.read_csv(STAGE0 / "parity.csv")
    assert len(par) == 145
    assert par["rel_err_raw"].max() <= 1e-9 and par["rel_err_cached"].max() <= 1e-9
    assert par["rel_err_gain_0p1"].max() <= 1e-12 and par["rel_err_gain_10"].max() <= 1e-12
    tgt = pd.read_csv(STAGE0 / "parity_targets.csv")
    imaged = tgt[tgt["dose"] > 0]
    assert len(imaged) == 47 and imaged["rel_err_vs_doses_csv"].max() <= 1e-9
    s = json.loads((STAGE0 / "summary.json").read_text())
    assert s["t01_pass"] and s["t02_pass"]
    base = pd.read_csv(STAGE0 / "baseline_source.csv")
    assert base["first_fired"].sum() == 24 and (base.loc[base["first_fired"], "delta_log"].abs() < 1e-12).all()
