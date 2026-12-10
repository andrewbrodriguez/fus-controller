"""The MATLAB readout against the Python engine, from the files a MATLAB run leaves in ``results/online_dose/``.

``matlab/run_checks.m`` replays Mice 1-8 through ``dose_update.m`` / ``predict_delivery_core.m`` and writes
``matlab_parity_out.csv`` (one row per recording: session-baseline dose, the quantiles of both models, the table text) and
``matlab_checks.json`` (every check, with the models file's SHA-256). These tests compare that output with Python's own
answers. They need no MATLAB: they fail if the committed MATLAB results disagree with Python or belong to another table.
"""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from fus import online
from fus.readout import _short

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/online_dose"
PARITY = OUT / "matlab_parity_out.csv"
CHECKS = OUT / "matlab_checks.json"
BASELINE = OUT / "baseline_source.csv"
MODELS = ROOT / "matlab/delivery_models.json"

pytestmark = pytest.mark.skipif(not (PARITY.exists() and BASELINE.exists()), reason="MATLAB parity output not on this machine")


@pytest.fixture(scope="module")
def mat():
    return pd.read_csv(PARITY, keep_default_na=False)


@pytest.fixture(scope="module")
def models():
    return online.DeliveryModels.load(MODELS)


def test_every_imaged_recording_is_there_once(mat):
    assert sorted(mat["mouse"].unique()) == list(range(1, 9))
    assert not mat.duplicated(["mouse", "recording"]).any()
    assert len(mat) == 49


def test_matlab_dose_is_the_python_session_dose(mat):
    py = pd.read_csv(BASELINE).set_index(["mouse", "recording"])["dose_session"]
    got = mat.set_index(["mouse", "recording"])["dose"]
    assert got.index.isin(py.index).all(), "a recording the MATLAB replay used is not in the Stage 0 table"
    want = py.loc[got.index]
    rel = np.abs(got - want) / want
    assert rel.max() <= 1e-9, rel.max()


@pytest.mark.parametrize("model, col", [("M3a", "m3a"), ("M2", "m2")])
def test_matlab_quantiles_are_the_python_lookup(mat, models, model, col):
    for _, r in mat.iterrows():
        p = models.predict(model, float(r["dose"]))
        assert r[f"{col}_status"] == p.status, (r["mouse"], r["recording"])
        if p.ok:
            got = np.array([r[f"{col}_q{k}"] for k in ("05", "25", "50", "75", "95")], float)
            assert np.abs(got - np.array(p.q)).max() <= 1e-9, (r["mouse"], r["recording"])


def test_matlab_table_text_is_the_python_text(mat, models):
    for _, r in mat.iterrows():
        p = models.predict("M3a", float(r["dose"]))
        if p.ok:
            q = p.percent()
            want = f"{_short(q[2])}%  ({_short(q[0])}-{_short(q[4])}%)"
        else:
            want = {"below_range": "out of range", "above_range": "out of range", "no_dose": "--"}[p.status]
        assert r["m3a_table_text"] == want, (r["mouse"], r["recording"], r["m3a_table_text"], want)


@pytest.mark.skipif(not CHECKS.exists(), reason="matlab_checks.json is not on this machine")
def test_the_committed_matlab_checks_passed_on_this_models_file():
    c = json.loads(CHECKS.read_text())
    assert c["all_pass"] is True
    assert all(k["ok"] for k in c["checks"]), [k["name"] for k in c["checks"] if not k["ok"]]
    assert c["models_sha256"] == hashlib.sha256(MODELS.read_bytes()).hexdigest(), \
        "delivery_models.json changed after the MATLAB checks were run: re-run matlab/run_checks.m"
    assert c["parity"]["max_dose_rel_err"] <= 1e-9 and c["parity"]["max_q_abs_err"] <= 1e-9
    assert c["timing"]["p999_pct_cycle"] <= 5 and c["timing"]["max_pct_cycle"] <= 5
    assert len(c["checks"]) >= 15


TRIAL = ROOT / "results" / "online_dose" / "newscopetool_trial.json"


@pytest.mark.skipif(not TRIAL.exists(), reason="newscopetool_trial.json is not on this machine")
def test_the_committed_newscopetool_trial_passed_on_this_models_file():
    """scripts/newscopetool_trial.py: the lab's controller, emulated devices, Mouse 7's recorded spectra."""
    r = json.loads(TRIAL.read_text())
    assert r["all_ok"] is True and all(r[s]["ok"] is True for s in ("A", "B", "C", "C2", "D"))
    assert r["models_sha256"] == hashlib.sha256(MODELS.read_bytes()).hexdigest(), \
        "delivery_models.json changed after the NewScopeTool trial was run: re-run scripts/newscopetool_trial.py"
    assert r["A"]["max_rel_err"] <= 1e-12 and r["A"]["target1_vs_python"] <= 1e-12 and r["A"]["popup_vs_decider"] <= 1e-12
    assert r["B"]["stored_vs_python"] <= 1e-12 and r["B"]["targets_run"] == [1, 2, 3, 4, 5, 6]
    assert r["session_file"]["verdict"] == "spectra and settings as in training"
    # C: the target list was cut, so SONICATE made the controller initialise again (assumption A13, run): the plain decider is
    # back, B's records are still in `parameters`, and the window used this press's baseline all the same
    C, C2, D = r["C"], r["C2"], r["D"]
    assert C["decider_after"] == "ScopeTool_Decider" and C["old_records_left"] is True and C["targets"] == 4
    assert C["rel_err"] <= 1e-12 and C["old_records_would_be_off"] > 0.3, "the stale records must be distinguishable here"
    assert C["ctrl_warn"] is True and C["stop_tags_shown"] == 0 and C["past_limit"] >= 1
    assert C["session_file"]["other_decider"] == [1, 2, 3, 4]
    assert C2["decider_vs_formula"] <= 1e-12 and C2["popup_vs_formula"] <= 1e-12 and C2["current"] == [False, False, True, False]
    # D: STOP drops the burst being read; firing the target again starts it over under its own baseline
    assert D["bursts_after_stop"] == [52, 19, 0] and D["bursts"] == [52, 52, 52]
    assert D["decider_vs_formula"] <= 1e-12 and D["popup_vs_formula"] <= 1e-12

