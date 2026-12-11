"""Retraining BubbleBeat from a table of labelled targets: the table's rules, the refit, and the lab's command.

``final_model/retrain.py`` is the one place the BubbleBeat model file is fit; ``scripts/export_delivery_models.py`` (this
project's file) and ``scripts/fit_delivery_model.py`` (the lab's retrain) both call it, on a CSV with one row per target
(``data/delivery_training_targets.csv`` holds the 47 the shipped model was fit on). These tests hold the two to each other: a
refit from the committed table reproduces the shipped coefficients exactly, the rest of the file is carried over untouched,
and what the command writes is a file the readout accepts. The MATLAB half (the loader, the drop-in replay) runs with
``FUS_TEST_MATLAB=1``.
"""

import glob
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
MAT = ROOT / "matlab"
TABLE = ROOT / "data" / "delivery_training_targets.csv"
SHIPPED = MAT / "delivery_models.json"

pytest.importorskip("final_model")
from final_model import retrain  # noqa: E402
from final_model.retrain import TableError  # noqa: E402
from fus.modelfile import validate  # noqa: E402


def _script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


fit_cli = _script("fit_delivery_model")


@pytest.fixture(scope="module")
def table():
    return retrain.read_table(TABLE)


# ---------------------------------------------------------------------------
# the table


def test_the_committed_table_is_a_valid_training_table(table):
    assert list(table.columns)[:9] == list(retrain.TABLE_COLUMNS)
    assert len(table) == 47 and sorted(table["mouse"].unique()) == list(range(1, 9))
    assert (table["k"] <= table["n"]).all() and (table["dose"] > 0).all()
    assert not table.duplicated(["mouse", "target"]).any()


def test_the_table_reads_back_exactly_what_was_written(table, tmp_path):
    f = tmp_path / "t.csv"
    retrain.write_table(table, f)
    back = retrain.read_table(f)
    pd.testing.assert_frame_equal(back[list(retrain.TABLE_COLUMNS)], table[list(retrain.TABLE_COLUMNS)], check_exact=True)
    assert f.read_bytes() == TABLE.read_bytes(), "the committed file is what write_table writes"


def test_the_committed_table_is_what_the_projects_pipeline_builds(table):
    ex = _script("export_delivery_training_table")
    try:
        fresh = ex.build()
    except FileNotFoundError as e:
        pytest.skip(f"the project's results are not on this machine ({e})")
    pd.testing.assert_frame_equal(table[list(retrain.TABLE_COLUMNS)], fresh[list(retrain.TABLE_COLUMNS)], check_exact=True)


@pytest.mark.parametrize("edit, word", [
    (lambda t: t.drop(columns=["u3c"]), "missing column"),
    (lambda t: t.assign(k=t["n"] + 1), "0 <= k <= n"),
    (lambda t: t.assign(n=0), "0 <= k <= n"),
    (lambda t: t.assign(dose=-1.0), "dose must be positive"),
    (lambda t: pd.concat([t, t.iloc[:1]]), "appears twice"),
    (lambda t: t.assign(dz7=np.where(np.arange(len(t)) == 3, np.nan, t["dz7"])), "dz7"),
    (lambda t: t.assign(k=t["k"] + 0.5), "whole numbers"),
    (lambda t: t[t["mouse"] <= 2], "at least 3 mice"),
    (lambda t: t.iloc[:10], "at least 3 mice and 20 targets"),
])
def test_a_bad_table_is_refused_with_what_is_wrong(table, edit, word):
    t = edit(table[list(retrain.TABLE_COLUMNS)].copy())
    with pytest.raises(TableError, match=word):
        retrain.check_table(t)


def test_order_is_optional_and_columns_may_be_in_any_case(table, tmp_path):
    t = table[list(retrain.TABLE_COLUMNS)].drop(columns=["order"]).rename(columns=str.upper)
    f = tmp_path / "t.csv"
    t.to_csv(f, index=False)
    back = retrain.read_table(f)
    assert "order" in back.columns and back["order"].min() == 1


def test_extra_columns_from_the_export_are_ignored(table, tmp_path):
    t = table[list(retrain.TABLE_COLUMNS)].copy()
    t["valid"] = 1
    t["why"] = ""
    f = tmp_path / "t.csv"
    t.to_csv(f, index=False)
    assert len(retrain.read_table(f)) == 47


def test_rows_the_session_export_flagged_are_refused_until_dropped(table, tmp_path):
    t = table[list(retrain.TABLE_COLUMNS)].copy()
    t["valid"] = 1
    t["why"] = ""
    t.loc[4, "valid"] = 0
    t.loc[4, "why"] = "no level yet (no burst reached the goal)"
    with pytest.raises(TableError, match=r"1 row\(s\) are flagged not valid.*row 6: no level yet"):
        retrain.check_table(t)
    assert len(retrain.check_table(t[t["valid"] == 1])) == 46


# ---------------------------------------------------------------------------
# the refit


@pytest.fixture(scope="module")
def refit(tmp_path_factory):
    """One refit of the committed table against the shipped file, at quick settings (the table is Monte-Carlo noise at 50)."""
    new, info = fit_cli.refit(TABLE, SHIPPED, replicates=50, seed=fit_cli.DEFAULT_SEED, n_nominal=None, seed_check=False, quiet=True)
    return new, info


def test_a_refit_from_the_committed_table_reproduces_the_shipped_coefficients_exactly(refit):
    new, _ = refit
    old = json.loads(SHIPPED.read_text())["models"]["BubbleBeat"]
    e = new["models"]["BubbleBeat"]
    for k in ("coefficients", "fit", "dose_range", "kind", "feature_set", "eta_grid", "title", "badge", "summary"):
        assert e[k] == old[k], k
    assert e["features"] == old["features"]
    assert e["record"]["rmse_points"] == pytest.approx(old["record"]["rmse_points"], rel=1e-9)
    assert e["record"]["kind"] == old["record"]["kind"] == "loao_mice_1_8"


def test_the_rest_of_the_file_is_carried_over_untouched(refit):
    new, _ = refit
    old = json.loads(SHIPPED.read_text())
    for k in ("requires", "dose", "grid", "n_nominal", "quantile_levels", "dose_definition", "limits", "test_record_note"):
        assert new[k] == old[k], k
    for name in ("M3a", "M2"):
        assert new["models"][name] == old["models"][name], name
    assert list(new["models"]) == list(old["models"]) and new["script"] == "scripts/fit_delivery_model.py"
    assert new["seed_check"] is None


def test_the_new_file_is_one_the_readout_accepts_and_says_it_was_retrained(refit):
    new, _ = refit
    assert validate(new) == []
    e = new["models"]["BubbleBeat"]
    assert any(s.startswith("RETRAINED") and "47 targets of Mice 1-8" in s for s in e["limits"])
    assert e["source"]["table"] == "delivery_training_targets.csv" and e["source"]["n_targets"] == 47
    assert e["source"]["table_sha256"] == hashlib.sha256(TABLE.read_bytes()).hexdigest()
    assert e["source"]["base_sha256"] == hashlib.sha256(SHIPPED.read_bytes()).hexdigest()
    t = np.asarray(e["table"])
    assert t.shape == (len(e["eta_grid"]), 5) and (np.diff(t, axis=1) >= 0).all()


def test_adding_a_mouse_changes_the_fit_and_the_record(table, tmp_path):
    """The lab's case: its own targets appended to ours. Mouse 9 is Mouse 8's rows with other cell counts."""
    extra = table[table["mouse"] == 8].copy()
    extra["mouse"] = 9
    extra["k"] = (extra["k"] * 0.5).round().astype(int)
    f = tmp_path / "more.csv"
    retrain.write_table(pd.concat([table, extra], ignore_index=True), f)
    new, info = fit_cli.refit(f, SHIPPED, replicates=50, seed=fit_cli.DEFAULT_SEED, n_nominal=None, seed_check=False, quiet=True)
    e = new["models"]["BubbleBeat"]
    old = json.loads(SHIPPED.read_text())["models"]["BubbleBeat"]
    assert validate(new) == []
    assert e["record"]["n_targets"] == 53 and e["record"]["kind"] == "loao_mice_1_9"
    assert e["fit"]["mice"] == list(range(1, 10)) and len(e["fit"]["mice"]) == len(old["fit"]["mice"]) + 1
    assert e["coefficients"] != old["coefficients"]
    assert e["features"]["mu_u"] == old["features"]["mu_u"], "the feature definition is not refit"
    assert e["features"]["sd_z7"] == old["features"]["sd_z7"]
    assert "53 targets of Mice 1-9" in [s for s in e["limits"] if s.startswith("RETRAINED")][0]
    assert new["models"]["M3a"] == json.loads(SHIPPED.read_text())["models"]["M3a"]


# ---------------------------------------------------------------------------
# the command


def test_the_command_writes_a_file_and_prints_the_record(tmp_path, capsys):
    out = tmp_path / "new_models.json"
    rc = fit_cli.main(["--table", str(TABLE), "--base", str(SHIPPED), "--out", str(out), "--replicates", "50", "--no-seed-check",
                       "--no-matlab-check"])
    text = capsys.readouterr().out
    assert rc == 0 and out.exists()
    doc = json.loads(out.read_text())
    assert validate(doc) == [] and doc["models"]["BubbleBeat"]["source"]["replicates"] == 50
    assert "wrote" in text and "record (leave-one-mouse-out, Mice 1-8" in text and "inside the 90% band" in text
    assert hashlib.sha256(out.read_bytes()).hexdigest()[:16] in text


def test_the_command_refuses_to_overwrite_the_file_it_replaces(tmp_path, capsys):
    copy = tmp_path / "models.json"
    shutil.copy2(SHIPPED, copy)
    before = copy.read_bytes()
    rc = fit_cli.main(["--table", str(TABLE), "--base", str(copy), "--out", str(copy)])
    assert rc == 2 and "--out must not be --base" in capsys.readouterr().err
    assert copy.read_bytes() == before


def test_the_command_says_what_is_wrong_with_a_table_and_writes_nothing(tmp_path, capsys):
    bad = tmp_path / "bad.csv"
    t = pd.read_csv(TABLE)
    t.loc[2, "k"] = t.loc[2, "n"] + 5
    t.to_csv(bad, index=False)
    out = tmp_path / "out.json"
    rc = fit_cli.main(["--table", str(bad), "--base", str(SHIPPED), "--out", str(out), "--no-matlab-check"])
    assert rc == 2 and "0 <= k <= n" in capsys.readouterr().err and not out.exists()


def test_the_command_refuses_a_base_that_is_not_a_valid_file(tmp_path, capsys):
    old = json.loads(SHIPPED.read_text())
    old["schema"] = 1
    base = tmp_path / "old_schema.json"
    base.write_text(json.dumps(old))
    rc = fit_cli.main(["--table", str(TABLE), "--base", str(base), "--out", str(tmp_path / "o.json"), "--no-matlab-check"])
    assert rc == 2 and "unsupported schema" in capsys.readouterr().err


def test_the_command_stops_when_the_base_was_fit_on_another_feature_definition(tmp_path):
    other = json.loads(SHIPPED.read_text())
    other["models"]["BubbleBeat"]["features"]["mu_u"] += 0.01
    base = tmp_path / "other_constants.json"
    base.write_text(json.dumps(other))
    with pytest.raises(SystemExit, match="constants differ from the feature definition"):
        fit_cli.refit(TABLE, base, replicates=50, seed=1, n_nominal=None, seed_check=False, quiet=True)


def test_the_exporter_and_the_command_share_the_one_fit():
    """The project's file is built by the same function the lab's command calls: no second implementation to drift."""
    src = (ROOT / "scripts" / "export_delivery_models.py").read_text()
    assert "retrain.fit_entry(" in src and "retrain.loao_record(" in src
    cli = (ROOT / "scripts" / "fit_delivery_model.py").read_text()
    assert "retrain.fit_entry(" in cli and "retrain.loao_record(" in cli


# ---------------------------------------------------------------------------
# opt-in: the readout's own code on the result


def _matlab():
    exe = os.environ.get("FUS_MATLAB") or os.environ.get("MATLAB_BIN") or shutil.which("matlab")
    if not exe:
        found = sorted(glob.glob("/Applications/MATLAB_*.app/bin/matlab"))
        exe = found[-1] if found else None
    return exe


RUN = os.environ.get("FUS_TEST_MATLAB") == "1"
HAVE_REPLAY = (MAT / "replay_data").exists() and len(list((MAT / "replay_data").glob("replay_mouse*.mat"))) == 8


@pytest.mark.skipif(not (RUN and _matlab() and HAVE_REPLAY), reason="set FUS_TEST_MATLAB=1 (needs MATLAB and matlab/replay_data/)")
def test_a_session_exported_in_matlab_feeds_the_fit_as_the_lab_would_use_it(table, tmp_path):
    """The whole path across the language boundary: a saved session -> export_training_rows -> labels added by hand -> appended to
    the committed table -> checked, fit, and valid. Mouse 7 stands in for the lab's animal (id 11), its histology counts for the lab's."""
    session, rows = tmp_path / "session.mat", tmp_path / "rows_mouse11.csv"
    script = (f"cd('{MAT.as_posix()}'); o = sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', false, 'ReturnParameters', true, 'Model', ''); "
              "curparameters = o.parameters_final; curposx = struct(); MFtext = ''; "
              "curniscope = struct('Scope', 'PicoScope3403Dn', 'SampleRate', 5e6, 'NumSamples', 150000, 'ffttype', 2, 'fftaddwindow', 1); "
              f"save('{session.as_posix()}', 'curparameters', 'curposx', 'curniscope', 'MFtext'); "
              f"export_training_rows('{session.as_posix()}', 'Mouse', 11, 'CSV', '{rows.as_posix()}', 'Quiet', true);")
    r = subprocess.run([_matlab(), "-batch", script], capture_output=True, text=True, timeout=600)
    assert rows.exists(), r.stdout[-2000:] + r.stderr[-800:]
    ex = pd.read_csv(rows)
    assert list(ex.columns)[:9] == list(retrain.TABLE_COLUMNS) and len(ex) == 6
    assert (ex["valid"] == 1).all() and (ex["mouse"] == 11).all() and ex[["k", "n"]].isna().all().all()
    # the labels the lab adds by hand: here Mouse 7's own counts
    lab = table[table["mouse"] == 7].set_index("target")
    ex["k"], ex["n"] = ex["target"].map(lab["k"]), ex["target"].map(lab["n"])
    # without the labels the table is refused, naming the column
    with pytest.raises(TableError, match="k: 6 value"):
        retrain.check_table(pd.concat([table, ex.assign(k=np.nan, n=np.nan)], ignore_index=True))
    mine = tmp_path / "my_table.csv"
    pd.concat([table, ex], ignore_index=True).to_csv(mine, index=False)          # the committed rows have no `valid` column: blank
    t = retrain.read_table(mine)
    assert len(t) == 53 and sorted(t["mouse"].unique()) == list(range(1, 9)) + [11]
    new, _ = fit_cli.refit(mine, SHIPPED, replicates=50, seed=fit_cli.DEFAULT_SEED, n_nominal=None, seed_check=False, quiet=True)
    e = new["models"]["BubbleBeat"]
    assert validate(new) == [] and e["record"]["n_targets"] == 53 and 11 in e["fit"]["mice"]
    assert e["features"]["mu_u"] == json.loads(SHIPPED.read_text())["models"]["BubbleBeat"]["features"]["mu_u"]


@pytest.mark.skipif(not (RUN and _matlab() and HAVE_REPLAY), reason="set FUS_TEST_MATLAB=1 (needs MATLAB and matlab/replay_data/)")
def test_a_retrained_file_dropped_in_runs_the_decider_and_the_window_in_matlab(refit, tmp_path):
    new, _ = refit
    f = tmp_path / "retrained.json"
    f.write_text(json.dumps(new))
    script = (f"cd('{MAT.as_posix()}'); r = check_drop_in('{f.as_posix()}'); "
              "fprintf('DROPIN %d | %s | %s\\n', r.pass, r.sha12, r.why); exit(~r.pass);")
    r = subprocess.run([_matlab(), "-batch", script], capture_output=True, text=True, timeout=600)
    line = [ln for ln in r.stdout.splitlines() if ln.startswith("DROPIN")]
    assert line and line[0].startswith("DROPIN 1"), r.stdout[-2500:] + r.stderr[-800:]
    assert hashlib.sha256(f.read_bytes()).hexdigest().startswith(line[0].split("|")[1].strip())
