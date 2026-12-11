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


def _blocks(P, nb):
    """The controller's layout: target k's bursts from column (k-1)*nb on, the rest of its block NaN."""
    ks = sorted({int(k) for k in P["Sub_Sonication_Index"] if k >= 1})
    n = nb * len(ks)
    Q = dict(P, NMs=np.zeros((P["NMs"].shape[0], n)), Sub_Sonication_Index=np.full(n, np.nan),
             Burst_Number=np.full(n, np.nan))
    for k in ks:
        cols = _target_columns(P, k)
        dst = (k - 1) * nb + np.arange(cols.size)
        Q["NMs"][:, dst] = P["NMs"][:, cols]
        Q["Sub_Sonication_Index"][dst] = k
        Q["Burst_Number"][dst] = P["Burst_Number"][cols]
    return Q


def _window_B(P, pre=None):
    w = online.window_indices(P["f"], P["f_0"])
    pre = P["NMPREs"] if pre is None else pre
    return float(pre[w].sum(axis=0).mean())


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
    """Feed the engine at the given `big` values; NMPREs is zeroed once the first target is over (the controller's way:
    zero-volt bursts are only there while the first target of a SONICATE press runs)."""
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
    late.update(P, total)                                # zero-volt bursts while target 3 runs: the first of a new press
    assert late.dose(3) == pytest.approx(_expected_dose(P, 3), rel=1e-12)
    assert math.isnan(late.dose(1)) and math.isnan(late.dose(2))  # fired before them: no dose rather than a wrong one


def test_engine_needs_three_usable_baseline_bursts():
    P = _session()
    P["NMpresonication_N"] = 2
    eng = online.SessionEngine()
    eng.update(P, 4)
    assert math.isnan(eng.dose(1))
    P["NMpresonication_N"] = 5
    P["NMPREs"][:, [0, 1, 2]] = np.nan                   # two usable bursts left
    eng = online.SessionEngine()
    eng.update(P, 4)
    assert math.isnan(eng.dose(1))
    P["NMPREs"][:, 2] = 1.5                              # three usable
    eng.update(P, 4)
    assert np.isfinite(eng.dose(1))


def test_engine_replaces_everything_for_a_new_run():
    """A new run (the Controller Script again, or a changed number of targets): new arrays, filled as targets are fired."""
    P = _session()
    total = int(P["Sub_Sonication_Index"].astype(bool).sum())
    eng = _run(P, [1, total])
    before = eng.dose(2)
    Q = _session(bursts=(7, 9), seed=11)                 # a new mouse: different baseline, bursts restart
    Q["NMPREs"] = Q["NMPREs"] * 2.0
    for big in range(1, 17):                             # the new run's columns appear as they are fired
        seen = copy.deepcopy(Q)
        seen["Sub_Sonication_Index"][big:] = np.nan
        seen["Burst_Number"][big:] = np.nan
        if big > 7:
            seen["NMPREs"] = np.zeros_like(Q["NMPREs"])
        eng.update(seen, big)
    assert eng.targets == [1, 2]
    for k in (1, 2):
        assert eng.dose(k) == pytest.approx(_expected_dose(Q, k), rel=1e-12)
    assert eng.dose(2) != before


def test_engine_rebuilds_when_burst_count_goes_backwards_and_restarts_a_rerun_target():
    P = _session()
    total = int(P["Sub_Sonication_Index"].astype(bool).sum())
    eng = _run(P, [1, total])
    want = {k: eng.dose(k) for k in (1, 2, 3)}
    assert all(np.isfinite(list(want.values())))
    eng.update(P, 12)                                    # fewer bursts than seen: process the columns again
    assert eng.last_big == 12 and eng.n_bursts(2) == 2   # target 2 (the one at column 12) up to the index
    assert eng.targets == [1, 2, 3] and eng.dose(3) == pytest.approx(want[3], rel=1e-12)  # target 3 kept whole
    eng.update(P, total)
    assert all(eng.dose(k) == pytest.approx(want[k], rel=1e-12) for k in (1, 2, 3))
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


def test_engine_a_second_press_baseline_leaves_started_targets_alone():
    """Targets 1-3 in one SONICATE press, 4-5 in a second. The controller takes zero-volt bursts for the first target of
    each press (getDummys) and zeroes NMPREs before every target: the second press's baseline is for targets 4-5 only."""
    P = _session(bursts=(10, 8, 12, 9, 11))
    pre1 = P["NMPREs"].copy()
    pre2 = 2.5 * np.random.default_rng(8).uniform(1.0, 2.0, pre1.shape)
    B1, B2 = _window_B(P, pre1), _window_B(P, pre2)
    eng = online.SessionEngine()
    for j in range(int(P["Sub_Sonication_Index"].astype(bool).sum())):
        k, b = int(P["Sub_Sonication_Index"][j]), int(P["Burst_Number"][j])
        if b == 1:
            P["NMPREs"] = pre1.copy() if k == 1 else pre2.copy() if k == 4 else np.zeros_like(pre1)
        eng.update(P, j + 1)
        if k == 4 and b == 1:
            assert eng.B == pytest.approx(B2, rel=1e-12)  # the latest zero-volt bursts...
    for k in (1, 2, 3):                                   # ...did not touch the targets already fired
        assert eng.dose(k) == pytest.approx(_expected_dose(P, k, B1), rel=1e-12)
        assert eng.baseline(k) == (pytest.approx(B1, rel=1e-12), 5)
    for k in (4, 5):
        assert eng.dose(k) == pytest.approx(_expected_dose(P, k, B2), rel=1e-12)


def test_engine_catching_up_across_a_new_press_gives_its_baseline_to_the_running_target_only():
    """Calls are skipped (the window updates every 5th burst; target 3 is shorter than that), and the first call after
    target 3 lands in target 4, the first of a second press. Target 3 was fired in the first press: it keeps B1."""
    P = _session(bursts=(10, 8, 3, 9))
    pre1 = P["NMPREs"].copy()
    pre2 = 2.5 * np.random.default_rng(8).uniform(1.0, 2.0, pre1.shape)
    B1, B2 = _window_B(P, pre1), _window_B(P, pre2)
    c3, c4 = _target_columns(P, 3), _target_columns(P, 4)
    eng = online.SessionEngine()
    eng.update(P, 5)                                     # in target 1: B1
    gone = dict(P, NMPREs=np.zeros_like(pre1))
    eng.update(gone, int(c3[0]))                         # up to the end of target 2; target 3 never seen
    eng.update(dict(P, NMPREs=pre2), int(c4[4]) + 1)     # 5th burst of target 4: target 3 and target 4 in one call
    assert eng.dose(3) == pytest.approx(_expected_dose(P, 3, B1), rel=1e-12)
    w = online.window_indices(P["f"], F0)
    assert eng.dose(4) == pytest.approx((5 + P["NMs"][w][:, c4[:5]].sum() / B2) / 1e4, rel=1e-12)


@pytest.mark.parametrize("every", [1, 4])
def test_engine_a_target_fired_again_keeps_the_others(every):
    """The controller's block layout. Firing target 2 again (a new press: its block cleared, new zero-volt bursts) changes
    target 2 only; target 3, fired next in that press, takes the new baseline too. `every`: the hook's call rate."""
    nb = 14
    P = _blocks(_session(), nb)                          # targets of 10, 8 and 12 bursts
    B1 = _window_B(P)
    eng = online.SessionEngine()
    used = np.flatnonzero(np.isfinite(P["Sub_Sonication_Index"]))
    for i, j in enumerate(used):
        if i % every == every - 1 or j == used[-1]:
            eng.update(P, j + 1)
    before = {k: eng.dose(k) for k in (1, 2, 3)}
    assert before[3] == pytest.approx(_expected_dose(P, 3, B1), rel=1e-12)
    rng = np.random.default_rng(21)
    P["NMPREs"] = 3.0 * rng.uniform(1.0, 2.0, P["NMPREs"].shape)
    B2 = _window_B(P)

    def fire(k, n):
        blk = np.arange((k - 1) * nb, k * nb)
        P["Sub_Sonication_Index"][blk] = np.nan
        P["Burst_Number"][blk] = np.nan
        P["NMs"][:, blk] = 0.0
        for i in range(n):
            c = (k - 1) * nb + i
            P["NMs"][:, c] = rng.uniform(1.0, 2.0, P["NMs"].shape[0]) * 1.5
            P["Sub_Sonication_Index"][c], P["Burst_Number"][c] = k, i + 1
            if i % every == every - 1 or i == n - 1:
                eng.update(P, c + 1)

    fire(2, 6)
    assert eng.dose(1) == pytest.approx(before[1], rel=1e-12) and eng.dose(3) == pytest.approx(before[3], rel=1e-12)
    assert eng.dose(2) == pytest.approx(_expected_dose(P, 2, B2), rel=1e-12) and eng.n_bursts(2) == 6
    P["NMPREs"] = np.zeros_like(P["NMPREs"])           # the next target of the same press: no zero-volt bursts
    fire(3, 5)
    assert eng.dose(3) == pytest.approx(_expected_dose(P, 3, B2), rel=1e-12) and eng.n_bursts(3) == 5
    assert eng.dose(1) == pytest.approx(before[1], rel=1e-12)


def test_engine_a_replay_with_identical_spectra_in_a_new_session_takes_the_new_baselines():
    """What the NewScopeTool trial found: session A fires targets 1-3 in three presses, each press with its own zero-volt
    level; session B (the Controller Script loaded again, the same engine still running, as the pop-up is) replays the
    same spectra in one press with one level. Target 2's and 3's first bursts are identical to session A's, so only the
    controller's StartTime (set as each target's timer starts) tells the new firing from the old one."""
    nb = 14
    base = _blocks(_session(), nb)
    pre = base["NMPREs"].copy()
    eng = online.SessionEngine()

    def new_session():                                       # the controller's initialisation: empty columns
        n = base["NMs"].shape[1]
        return dict(base, NMs=np.zeros_like(base["NMs"]), Sub_Sonication_Index=np.full(n, np.nan),
                    Burst_Number=np.full(n, np.nan), StartTime=np.zeros(3))

    def fire(P, k, scale, stamp):                            # the target's timer starts, then its bursts arrive
        P["StartTime"][k - 1] = stamp
        P["NMPREs"] = scale * pre if scale else np.zeros_like(pre)
        for j in np.flatnonzero(base["Sub_Sonication_Index"] == k):
            P["NMs"][:, j] = base["NMs"][:, j]
            P["Sub_Sonication_Index"][j], P["Burst_Number"][j] = k, base["Burst_Number"][j]
            eng.update(P, j + 1)

    A = new_session()
    for k, scale in ((1, 1.0), (2, 1.5), (3, 2.0)):          # three presses: getDummys before each target
        fire(A, k, scale, 1000.0 + k)
    for k, scale in ((1, 1.0), (2, 1.5), (3, 2.0)):
        assert eng.dose(k) == pytest.approx(_expected_dose(A, k, scale * _window_B(A, pre)), rel=1e-12)
    B = new_session()                                        # a new session: one press, getDummys before target 1 only
    for k, scale in ((1, 1.0), (2, 0.0), (3, 0.0)):
        fire(B, k, scale, 2000.0 + k)
    for k in (1, 2, 3):
        assert eng.dose(k) == pytest.approx(_expected_dose(B, k, _window_B(B, pre)), rel=1e-12)


def test_engine_centres_the_window_on_nmdosef0_when_set():
    """The lab's two-AWG Controller Scripts store f_0 = F + 15.5 Hz (the mean of F and F + 31 Hz); the training files
    stored F. Without NMDoseF0 the window follows 2 f_0; with NMDoseF0 = F it is where training had it."""
    P = _session()
    P["f_0"] = F0 + 15.5
    w_mean, w_train = online.window_indices(P["f"], F0 + 15.5), online.window_indices(P["f"], F0)
    assert not np.array_equal(w_mean, w_train)                      # the shift moves the window on this axis
    total = int(P["Sub_Sonication_Index"].astype(bool).sum())
    for w, extra in ((w_mean, {}), (w_train, {"NMDoseF0": F0}), (w_mean, {"NMDoseF0": np.nan})):
        eng = _run(dict(P, **extra), range(1, total + 1))
        B = P["NMPREs"][w].sum(axis=0).mean()
        for k in (1, 2, 3):
            assert eng.dose(k) == pytest.approx((5 + P["NMs"][w][:, _target_columns(P, k)].sum() / B) / 1e4, rel=1e-12)
    assert online.dose_f0(dict(P, NMDoseF0=F0)) == F0 and online.dose_f0(dict(P, NMDoseF0=-1.0)) == F0 + 15.5


def test_engine_uses_the_deciders_recorded_baselines_when_nmpres_is_gone():
    """A fresh engine mid-session (the window's Reset button, or `clear`) finds NMPREs zeroed. The per-target baselines
    ScopeTool_Decider_Dose records (NMDoseBaseline, NMDoseBaselineN) give back the same doses; without them it waits."""
    P = _session()
    total = int(P["Sub_Sonication_Index"].astype(bool).sum())
    eng = _run(P, [1, total])
    want = {k: eng.dose(k) for k in (1, 2, 3)}
    B, nb = eng.baseline(1)
    P["NMPREs"] = np.zeros_like(P["NMPREs"])
    fresh = online.SessionEngine()
    fresh.update(P, total)
    assert fresh.targets == [] and math.isnan(fresh.dose(1))
    P["NMDoseBaseline"] = np.array([B, B, np.nan])     # target 3's record not written yet
    P["NMDoseBaselineN"] = np.array([nb, nb, 0])
    fresh.update(P, total)
    assert fresh.dose(1) == pytest.approx(want[1], rel=1e-12) and fresh.dose(2) == pytest.approx(want[2], rel=1e-12)
    assert math.isnan(fresh.dose(3)) and fresh.n_baseline == nb
    P["NMDoseBaseline"][2], P["NMDoseBaselineN"][2] = B, nb
    Q = copy.deepcopy(P)                                 # one more burst of target 3, now with its record
    j = total
    Q["NMs"][:, j], Q["Sub_Sonication_Index"][j], Q["Burst_Number"][j] = Q["NMs"][:, j - 1], 3, 13
    fresh.update(Q, total + 1)
    assert fresh.dose(3) == pytest.approx(_expected_dose(Q, 3, B), rel=1e-12)


def test_engine_trusts_a_deciders_record_only_for_the_firing_it_was_stamped_for():
    """ScopeTool_Decider_Dose stamps each target's records with that firing's StartTime (NMDoseStart). A record stamped for
    another firing was written before this one: a re-initialised controller, or a decider switched in mid-session, leaves
    it behind. It is not used (no dose rather than a wrong one); a session stored before the stamp existed is trusted."""
    P = _session()
    total = int(P["Sub_Sonication_Index"].astype(bool).sum())
    P["StartTime"] = np.array([1001.0, 1002.0, 1003.0])
    eng = _run(P, [1, total])
    want = [eng.dose(k) for k in (1, 2, 3)]
    B, nb = eng.baseline(1)
    P["NMPREs"] = np.zeros_like(P["NMPREs"])                  # a fresh engine mid-session: only the records tell
    P["NMDoseBaseline"], P["NMDoseBaselineN"] = np.array([B, B, B]), np.array([nb, nb, nb])

    def doses(**extra):
        fresh = online.SessionEngine()
        fresh.update(dict(P, **extra), total)
        return [fresh.dose(k) for k in (1, 2, 3)]

    assert doses() == pytest.approx(want, rel=1e-12)                                           # no stamp field: trusted
    assert doses(NMDoseStart=P["StartTime"].copy()) == pytest.approx(want, rel=1e-12)          # stamped for these firings
    assert all(math.isnan(d) for d in doses(NMDoseStart=P["StartTime"] - 100.0))               # all from an earlier firing
    mixed = doses(NMDoseStart=np.array([1001.0, 901.0, 1003.0]))                                # target 2's is old
    assert mixed[0] == pytest.approx(want[0], rel=1e-12) and mixed[2] == pytest.approx(want[2], rel=1e-12)
    assert math.isnan(mixed[1])
    assert all(math.isnan(d) for d in doses(NMDoseStart=np.full(3, np.nan)))                    # a stamp field with no stamps
    assert doses(StartTime=np.zeros(3), NMDoseStart=P["StartTime"] - 100.0) == pytest.approx(want, rel=1e-12)  # StartTime unknown


def test_engine_after_the_controller_initialises_ignores_the_old_sessions_records():
    """The controller's Initialize sets the plain decider back (ScopeToolController.m line 29) and init_sonication_data
    leaves the NMDose* fields alone: a new session's targets run under a decider that writes no records, with the old
    session's records and stamps still in `parameters`. The new session's one press has its own zero-volt level, and the
    spectra are the same as the old session's, so only the stamps tell the old records from the new baseline."""
    nb = 14
    base = _blocks(_session(), nb)
    pre = base["NMPREs"].copy()
    eng = online.SessionEngine()
    n = base["NMs"].shape[1]

    def fire(P, k, scale, stamp):
        P["StartTime"][k - 1] = stamp
        P["NMPREs"] = scale * pre if scale else np.zeros_like(pre)
        for j in np.flatnonzero(base["Sub_Sonication_Index"] == k):
            P["NMs"][:, j] = base["NMs"][:, j]
            P["Sub_Sonication_Index"][j], P["Burst_Number"][j] = k, base["Burst_Number"][j]
            eng.update(P, j + 1)

    old = dict(base, NMs=np.zeros_like(base["NMs"]), Sub_Sonication_Index=np.full(n, np.nan),
               Burst_Number=np.full(n, np.nan), StartTime=np.zeros(3))
    for k in (1, 2, 3):                                       # one press, the dose decider selected: it records
        fire(old, k, 1.0 if k == 1 else 0.0, 1000.0 + k)
    Bold = _window_B(old, pre)
    old["NMDoseBaseline"], old["NMDoseBaselineN"], old["NMDoseStart"] = np.full(3, Bold), np.full(3, 5), old["StartTime"].copy()
    new = dict(base, NMs=np.zeros_like(base["NMs"]), Sub_Sonication_Index=np.full(n, np.nan),
               Burst_Number=np.full(n, np.nan), StartTime=np.zeros(3), NMDoseBaseline=old["NMDoseBaseline"],
               NMDoseBaselineN=old["NMDoseBaselineN"], NMDoseStart=old["NMDoseStart"])
    for k in (1, 2, 3):                                       # Initialize, then one press at 2.5 times the zero-volt level
        fire(new, k, 2.5 if k == 1 else 0.0, 2000.0 + k)
    for k in (1, 2, 3):
        assert eng.dose(k) == pytest.approx(_expected_dose(new, k, 2.5 * Bold), rel=1e-12)
        assert eng.baseline(k)[0] == pytest.approx(2.5 * Bold, rel=1e-12)


def test_engine_says_when_the_zero_volt_spectra_look_like_db():
    """A dB spectrum (niscope.ffttype 1) gives negative window sums, which a linear amplitude cannot: no dose, and a reason."""
    P = _session()
    P["NMPREs"] = 20 * np.log10(P["NMPREs"] * 1e-4)    # about -60 dB
    eng = online.SessionEngine()
    eng.update(P, 4)
    assert math.isnan(eng.dose(1)) and eng.err == online.NEGATIVE_BASELINE
    P["NMPREs"] = 10 ** (P["NMPREs"] / 20) * 1e4      # linear again: the reason goes away
    eng.update(P, 4)
    assert eng.err == "" and np.isfinite(eng.dose(1))


def test_engine_skips_and_counts_bad_bursts_and_never_raises():
    P = _session()
    cols = _target_columns(P, 2)
    P["NMs"][:, cols[1]] = np.nan
    P["NMs"][:, cols[3]] = 0.0
    eng = _run(P, [1, int(P["Sub_Sonication_Index"].astype(bool).sum())])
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
    eng.update(P, 1)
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
    assert online.check_settings(online.Settings(837e3, 19.0735, 5, fft_type=2), REQ) == []
    assert "linear amplitude" in online.check_settings(online.Settings(837e3, 19.0735, 5, fft_type=1), REQ)[0]


# ---------------------------------------------------------------------------
# the table
# ---------------------------------------------------------------------------

needs_models = pytest.mark.skipif(not online.MODELS_JSON.exists(), reason="matlab/delivery_models.json not built")


@pytest.fixture(scope="module")
def models():
    return online.DeliveryModels.load()


@needs_models
def test_table_schema_and_shape(models):
    assert models.names == ["BubbleBeat", "M3a", "M2"] and models.default == "BubbleBeat"
    assert [models.kind(m) for m in models.names] == ["eta", "dose", "dose"]
    assert models.doc["schema"] == 1 and models.doc["n_nominal"] == 15085
    assert models.grid.shape == (200,) and np.all(np.diff(models.grid) > 0)
    lo, hi = models.dose_range
    assert models.grid[0] == pytest.approx(math.log(lo)) and models.grid[-1] == pytest.approx(math.log(hi))
    assert (lo, hi) == pytest.approx((0.3422, 3.3316), abs=1e-4)
    assert models.doc["requires"]["f0_hz"] == 837000.0 and models.doc["dose"]["half_window_bins"] == 20
    for name in ("M3a", "M2"):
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
    assert list(parsed["models"]) == list(committed["models"])
    for m in parsed["models"]:
        assert list(parsed["models"][m]) == list(committed["models"][m]), m
    assert np.asarray(parsed["models"]["M3a"]["table"]).shape == (12, 5)
    assert np.asarray(parsed["models"]["BubbleBeat"]["table"]).shape == (len(parsed["models"]["BubbleBeat"]["eta_grid"]), 5)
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
