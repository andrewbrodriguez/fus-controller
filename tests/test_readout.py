"""The readout's logic (``fus.readout``) and the Stage 1 window (``scripts/sim_delivery_popup.py``), on synthetic recordings.

The window is built on Qt's offscreen platform, so no display is needed; the test is skipped if PyQt6 is missing.
"""

import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import fus  # noqa: F401
from fus import online, readout, replay

ROOT = Path(__file__).resolve().parents[1]
F0, DF = 837e3, 19.0735
needs_models = pytest.mark.skipif(not online.MODELS_JSON.exists(), reason="matlab/delivery_models.json not built")


def _fake(name="Target1", seed=0, position=1, n_bursts=14, boost=1500.0, reference=False, interlock=False):
    """A recording whose sonicating bursts are loud enough to land inside the models' dose range."""
    rng = np.random.default_rng(seed)
    f = 1.60e6 + DF * np.arange(7900)
    i0 = int(np.argmin(np.abs(f - 2 * F0)))
    band = rng.uniform(1.0, 2.0, (n_bursts, 2 * replay.CACHE_HALF_BINS + 1))
    band[5:] *= boost * np.linspace(1.0, 2.5, n_bursts - 5)[:, None]
    meta = {"posx.NBursts": 120.0} if reference else {}
    wbc = np.zeros(n_bursts)
    wbc[8:10] = 0.5
    return replay.ReplayRecording(
        mouse=7, recording=name, position=position, f0_hz=F0, df_hz=DF, sample_rate_hz=5e6, n_freq=131072,
        prf_hz=1.0, n_baseline=5, n_bursts=n_bursts, band=band,
        band_freq=f[i0 - replay.CACHE_HALF_BINS:i0 + replay.CACHE_HALF_BINS + 1], wb_band=rng.uniform(1, 2, (n_bursts, 121)),
        volt=np.linspace(0.05, 0.1, n_bursts), hh=np.zeros(n_bursts), wb_ctrl=wbc, goal_lo=0.7, goal_hi=0.8,
        goal_end_lo=0.7, goal_end_hi=0.8, interlock=interlock, wb_thresh=0.1, fdivider_log10=0.0, tracktime=1.0, meta=meta)


@pytest.fixture(scope="module")
def models():
    return online.DeliveryModels.load()


def _session(models, n=3, **kw):
    recs = [_fake(f"Target{k}", seed=k, position=k, reference=(k == 1), interlock=(k == 2)) for k in range(1, n + 1)]
    return readout.ReadoutSession(replay.build_struct(recs), models, **kw)


@needs_models
def test_nothing_is_shown_before_the_first_burst(models):
    s = _session(models)
    st = s.shown()
    assert (st.pos, st.ssn, st.prediction) == (0, None, None) and math.isnan(st.dose)
    assert s.session_table()[0]["bursts"] == 0 and s.session_table()[0]["prediction"] == "--"


@needs_models
def test_range_guard_then_a_prediction_as_the_dose_grows(models):
    s = _session(models)
    first = s.step(1) and s.shown()
    assert first.prediction.status == "below_range" and "outside the range" in first.text
    s.seek(9)                                            # the whole first target
    st = s.shown()
    lo, hi = models.dose_range
    assert lo <= st.dose <= hi and st.prediction.ok and st.text.startswith(f"{st.prediction.percent()[2]:.0f}% GFP+")
    q = st.prediction.percent()
    assert list(q) == sorted(q)
    assert readout.IF_STOPPED == "If stopped now"


@needs_models
def test_the_band_does_not_depend_on_how_many_bursts_have_passed(models):
    s = _session(models)
    s.seek(9)
    a = s.shown().prediction.q
    s.seek(0)
    s.seek(9)
    assert s.shown().prediction.q == a, "same dose, same band: nothing narrows with time"


@needs_models
def test_session_table_marks_current_and_blanks_the_targets_to_come(models):
    s = _session(models)
    s.seek(12)                                           # target 1 done (9 bursts), target 2 has 3
    rows = s.session_table()
    assert [r["current"] for r in rows] == [False, True, False]
    assert rows[0]["bursts"] == 9 and rows[0]["done"] and rows[1]["bursts"] == 3 and not rows[1]["done"]
    assert rows[2]["bursts"] == 0 and rows[2]["prediction"] == "--" and math.isnan(rows[2]["dose"])
    assert rows[0]["events"] == 2 and rows[0]["goal_reduced"] is False


@needs_models
def test_goal_reduced_is_only_revealed_when_the_target_has_ended(models):
    s = _session(models)
    s.seek(9 + 4)                                        # inside target 2, which the older controller interlocked
    assert not s.shown().goal_reduced_known
    s.seek(9 + 9)
    assert s.shown().goal_reduced_known
    assert s.session_table()[1]["goal_reduced"]


@needs_models
@pytest.mark.parametrize("mode,mid,end", [("end", False, True), ("never", False, False), ("always", True, True)])
def test_measured_value_follows_the_reveal_setting(models, mode, mid, end):
    s = _session(models, truth={1: 0.31}, reveal=mode)
    s.seek(5)
    assert (s.measured(1, 1) is not None) == mid
    s.seek(9)
    assert (s.measured(1, 1) is not None) == end
    if end:
        assert s.measured(1, 1) == pytest.approx(31.0)
    assert s.measured(2, 2) is None, "no measurement for that position"


@needs_models
def test_the_measured_value_is_never_an_input(models):
    a = _session(models, truth={1: 0.01, 2: 0.01, 3: 0.01})
    b = _session(models, truth={1: 0.99, 2: 0.99, 3: 0.99})
    pd.testing.assert_frame_equal(a.packets, b.packets)
    assert a.to_frame().drop(columns=[]).equals(b.to_frame())


@needs_models
def test_relative_readout_needs_the_reference_to_have_finished(models):
    s = _session(models, show_relative=True, model="M3a")
    s.seek(5)
    assert s.shown().relative is None
    s.seek(9 + 9)                                        # the reference (target 1) is done, target 2 is complete
    st = s.shown()
    assert st.reference_ssn == 1 and st.relative is not None and "vs reference SSN 1" in st.relative_text
    assert st.relative.ratio_lo <= st.relative.ratio_median <= st.relative.ratio_hi
    s.model = "M2"
    assert s.shown().relative is None


@needs_models
def test_wrong_acquisition_settings_suppress_the_prediction_but_not_the_dose(models):
    recs = [_fake()]
    s = readout.ReadoutSession(replay.apply_faults(replay.build_struct(recs), settings="wrong-df"), models)
    s.seek(9)
    st = s.shown()
    assert st.guard and "bin width" in st.guard[0] and st.prediction.status == "not_validated"
    assert np.isfinite(st.dose) and "not validated" in st.text
    assert not s.to_frame()["in_range"].any()


@needs_models
def test_export_has_one_row_per_burst_with_the_file_hash(models):
    s = _session(models)
    df = s.to_frame()
    assert len(df) == 27 and df["models_sha256"].nunique() == 1 and df["models_sha256"].iloc[0] == models.sha256
    assert {"ssn", "burst", "dose", "model", "q05", "q50", "q95", "status", "in_range", "baseline_source"} <= set(df.columns)
    assert (df.loc[df["in_range"], "q05"] <= df.loc[df["in_range"], "q95"]).all()
    assert len(s.to_frame(upto=5)) == 5


@needs_models
def test_summary_and_info_text(models):
    s = _session(models, truth={1: 0.2, 2: 0.3, 3: 0.4}, model="M3a")
    summ = s.summary()
    assert list(summ["ssn"]) == [1, 2, 3] and summ["bursts"].tolist() == [9, 9, 9]
    assert summ["measured_pct"].tolist() == pytest.approx([20.0, 30.0, 40.0])
    text = s.info_text()
    assert "RMSE 10.8 points" in text and "17 points" in text and models.sha256[:16] in text
    s.model = "M2"
    assert "RMSE 10.7 points" in s.info_text()
    s.model = "BubbleBeat"
    text = s.info_text()
    rec = models.doc["models"]["BubbleBeat"]["record"]
    assert "EXPLORATORY" in text and "no held-out test" in text and f"RMSE {rec['rmse_points']:.1f} points" in text
    assert "not something to aim for" in text and "17 points" not in text
    with pytest.raises(KeyError):
        readout.ReadoutSession(s.struct, models, model="M9")
    with pytest.raises(KeyError):
        s.model = "M9"


@needs_models
def test_model_switch_changes_the_band_not_the_dose(models):
    s = _session(models, model="M3a")
    s.seek(9)
    d3, p3 = s.shown().dose, s.shown().prediction
    s.model = "M2"
    d2, p2 = s.shown().dose, s.shown().prediction
    assert d3 == d2 and p3.q != p2.q
    assert (p3.q[4] - p3.q[0]) > (p2.q[4] - p2.q[0])


@needs_models
def test_bubblebeat_is_the_default_and_its_terms_have_a_line_of_their_own(models):
    s = _session(models)
    assert s.model == "BubbleBeat" and s.bubble is not None and "EXPLORATORY" in s.badge_note
    s.seek(9)
    st = s.shown()
    # nine bursts: no level yet (the fake recordings never reach the goal) and no sync (45 bursts needed)
    assert st.parts_text.strip() == "BubbleBeat terms (logit):  level --  |  sync off (9/45 bursts)"
    assert st.prediction.ok and st.prediction.eta == pytest.approx(
        models.doc["models"]["BubbleBeat"]["coefficients"]["beta0"]
        + models.doc["models"]["BubbleBeat"]["coefficients"]["beta1"] * math.log(st.dose))
    d = st.dose
    s.model = "M3a"
    assert s.shown().dose == d and s.shown().parts_text == "" and s.bubble is None
    s.model = "BubbleBeat"
    assert s.shown().parts_text == st.parts_text
    df = s.to_frame()
    assert {"bb_level", "bb_sync"} <= set(df.columns) and df["bb_level"].isna().all() and df["bb_sync"].isna().all()
    assert s.problems() == []


@needs_models
def test_bubblebeat_settings_the_model_was_not_fit_on_suppress_its_number(models):
    # the same kind of session, with the lab decider's voltage baseline subtraction switched on
    struct = replay.build_struct([_fake(f"Target{k}", seed=k, position=k) for k in (1, 2, 3)])
    base = struct.parameters
    struct.parameters = lambda big: {**base(big), "usebl": 1.0}
    t = readout.ReadoutSession(struct, models)
    t.seek(9)
    st = t.shown()
    assert st.prediction.status == "not_validated" and any("usebl" in g for g in st.guard) and np.isfinite(st.dose)
    t.model = "M3a"
    assert t.shown().prediction.ok, "the dose-only models do not read the harmonic level"


# ---------------------------------------------------------------------------
# the window
# ---------------------------------------------------------------------------


@needs_models
def test_the_window_builds_and_plays_offscreen(models, tmp_path, monkeypatch):
    pytest.importorskip("PyQt6")
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")   # not os.environ: it must not leak into later tests' MATLAB subprocesses
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        import sim_delivery_popup as sim
    finally:
        sys.path.pop(0)
    recs = [_fake(f"Target{k}", seed=k, position=k, reference=(k == 1), interlock=(k == 2)) for k in (1, 2, 3)]
    monkeypatch.setattr(replay, "load_mouse", lambda mouse, cache=True: recs)
    monkeypatch.setattr(replay, "ground_truth", lambda mouse: {1: 0.25, 2: 0.4})
    from PyQt6 import QtWidgets
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    args = sim.parse(["--mouse", "7", "--speed", "Max", "--relative"])
    win = sim.build_window(args)
    assert "Delivery readout" in win.windowTitle() and win.table.rowCount() == 3
    assert win.dose_lbl.text().strip().endswith("--")
    win.advance(9)
    app.processEvents()
    assert "If stopped now" in win.pred_lbl.text() and "GFP+" in win.pred_lbl.text()
    assert win.settings_lbl.text().startswith("Settings check: OK")
    assert win.table.item(0, 5).text().startswith(("2", "1", "3", "4", "5")) and win.table.item(0, 6).text() == "25%"
    assert win.session.model == "BubbleBeat" and "BubbleBeat terms (logit)" in win.rel_lbl.text()
    assert "BubbleBeat" in win.box.title() and "EXPLORATORY" in win.status.text()
    win.model_box.setCurrentIndex(models.names.index("M2"))
    assert win.session.model == "M2" and "M2" in win.model_box.currentText()
    assert "BubbleBeat terms" not in win.rel_lbl.text() and "dose-only" in win.box.title()
    win.advance(9)
    assert "stepped its goal down" in win.events_lbl.text()
    win.play()
    for _ in range(20):
        win.tick()
    assert win.session.done and not win.playing
    out = win.export_csv(tmp_path / "x.csv")
    assert len(pd.read_csv(out)) == 27
    win.reset()
    assert win.session.pos == 0
    win.close()


@needs_models
def test_headless_run_writes_the_csv(models, tmp_path, monkeypatch, capsys):
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        import sim_delivery_popup as sim
    finally:
        sys.path.pop(0)
    recs = [_fake(f"Target{k}", seed=k, position=k) for k in (1, 2, 3)]
    monkeypatch.setattr(replay, "load_mouse", lambda mouse, cache=True: recs)
    monkeypatch.setattr(replay, "ground_truth", lambda mouse: {1: 0.25})
    out = tmp_path / "r.csv"
    assert sim.main(["--headless", "--mouse", "7", "--dump-csv", str(out)]) == 0
    text = capsys.readouterr().out
    assert "Mouse 7 - BubbleBeat - baseline session - 3 targets, 27 bursts" in text and "wrote" in text
    df = pd.read_csv(out)
    assert len(df) == 27 and df["status"].isin(["ok", "below_range", "above_range"]).all()
    for flag in (["--inject-nans", "0.2"], ["--drop-bursts", "0.2"], ["--settings", "wrong-carrier"],
                 ["--spectra-gain", "10"], ["--baseline-source", "target"], ["--model", "M2"], ["--model", "M3a"]):
        assert sim.main(["--headless", "--mouse", "7", *flag]) == 0
        assert "nan" not in capsys.readouterr().out.lower().replace("nan%", "")
