"""``delivery_models.json``: the rules a file must meet, held to one verdict by Python and by the readout's MATLAB loader.

``matlab/load_delivery_models.m`` is the judge on the lab's computer and ``fus.modelfile.validate`` is the same rules in Python,
so that a file the lab retrains is refused here, before it is copied across, for the reasons MATLAB would refuse it. This file
checks the Python half on a set of broken files and, with ``FUS_TEST_MATLAB=1``, runs the MATLAB loader on the same set (one MATLAB
start for all of them) and requires the same accept/refuse for every one.
"""

import copy
import glob
import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from fus import modelfile, online
from fus.modelfile import ModelFileError, dump, require_valid, validate

ROOT = Path(__file__).resolve().parents[1]
MAT = ROOT / "matlab"
SHIPPED = MAT / "delivery_models.json"


def _path(d, path):
    for k in path[:-1]:
        d = d[k]
    return d, path[-1]


def _set(path, value):
    def f(d):
        parent, k = _path(d, path)
        parent[k] = value
    return f


def _del(*path):
    def f(d):
        parent, k = _path(d, path)
        del parent[k]
    return f


def _edit(path, fn):
    def f(d):
        parent, k = _path(d, path)
        parent[k] = fn(parent[k])
    return f


def _row_edit(path, i, j, value):
    def f(d):
        parent, k = _path(d, path)
        parent[k][i][j] = value
    return f


# name: (what to do to a copy of the shipped file, the words every refusal must contain - None when the readout must accept it)
VARIANTS = {
    # what the readout must accept: the file as shipped, and the ones a lab might build
    "as_shipped": (lambda d: None, None),
    "without_M3a": (_del("models", "M3a"), None),
    "without_M3a_and_M2": (lambda d: [d["models"].pop("M3a"), d["models"].pop("M2")] and None, None),
    "without_BubbleBeat": (_del("models", "BubbleBeat"), None),
    "extra_fields_are_ignored": (lambda d: d.update(note_from_the_lab="x") or d["models"]["BubbleBeat"].update(extra=1), None),
    "no_seed_check": (_set(("seed_check",), None), None),
    # what it must refuse, and why
    "schema_1": (_set(("schema",), 1), "unsupported schema"),
    "schema_missing": (_del("schema"), "unsupported schema"),
    "schema_as_text": (_set(("schema",), "2"), "unsupported schema"),
    "not_an_object": (lambda d: None, "not a JSON object"),             # replaced by REPLACE below
    "no_models": (_set(("models",), {}), "no models"),
    "models_is_a_list": (_set(("models",), []), "no models"),
    "requires_missing": (_del("requires"), "missing field requires"),
    "carrier_zero": (_set(("requires", "f0_hz"), 0), "must be positive"),
    "limits_missing": (_del("limits"), "missing field limits"),
    "limits_empty": (_set(("limits",), []), "limits: needs a list of texts"),
    "limits_not_text": (_set(("limits",), [1, 2]), "limits: needs a list of texts"),
    "created_missing": (_del("created"), "created: missing"),
    "quantile_levels_other": (_set(("quantile_levels",), [0.1, 0.25, 0.5, 0.75, 0.95]), "quantile_levels must be"),
    "grid_not_increasing": (lambda d: d["grid"]["log_dose"].__setitem__(5, d["grid"]["log_dose"][4]), "bad grid"),
    "grid_one_point": (_set(("grid", "log_dose"), [0.0]), "bad grid"),
    "dose_range_is_not_the_grid": (_edit(("dose", "range"), lambda r: [r[0], r[1] * 1.1]), "dose range does not match the grid"),
    "model_without_title": (_del("models", "BubbleBeat", "title"), "title missing"),
    "model_without_record": (_del("models", "BubbleBeat", "record"), "needs a record"),
    "test_model_without_record": (_del("models", "M3a", "test_mice_7_8"), "needs a record"),
    "record_missing_a_number": (_del("models", "BubbleBeat", "record", "rmse_points"), "record: needs"),
    "unknown_kind": (_set(("models", "BubbleBeat", "kind"), "mystery"), "unknown kind"),
    "unknown_feature_set": (_set(("models", "BubbleBeat", "feature_set"), "bubblebeat_v2"), "feature_set"),
    "feature_set_missing": (_del("models", "BubbleBeat", "feature_set"), "feature_set"),
    "eta_table_one_row_short": (lambda d: d["models"]["BubbleBeat"]["table"].pop(), "bad table"),
    "eta_table_four_columns": (_edit(("models", "BubbleBeat", "table"), lambda t: [r[:4] for r in t]), "bad table"),
    "dose_table_one_row_short": (lambda d: d["models"]["M3a"]["table"].pop(), "bad table"),
    "table_value_above_one": (_row_edit(("models", "BubbleBeat", "table"), 3, 4, 1.5), "bad table"),
    "table_value_negative": (_row_edit(("models", "BubbleBeat", "table"), 3, 0, -0.1), "bad table"),
    "quantiles_cross": (_row_edit(("models", "BubbleBeat", "table"), 10, 0, 0.999), "quantiles cross"),
    "dose_quantiles_cross": (_row_edit(("models", "M3a", "table"), 10, 0, 0.999), "quantiles cross"),
    "eta_grid_not_increasing": (lambda d: d["models"]["BubbleBeat"]["eta_grid"].reverse(), "bad eta grid"),
    "theta_has_one_number": (_set(("models", "BubbleBeat", "coefficients", "theta"), [1.0]), "bad coefficients"),
    "coefficient_missing": (_del("models", "BubbleBeat", "coefficients", "beta1"), "bad coefficients"),
    "feature_sd_zero": (_set(("models", "BubbleBeat", "features", "sd_u"), 0), "bad feature constants"),
    "burst_count_too_low": (_set(("models", "BubbleBeat", "features", "min_sync_bursts"), 2), "bad burst counts"),
    "feature_requirements_missing": (_del("models", "BubbleBeat", "features", "requires"), "bad requirements"),
    "feature_range_reversed": (_set(("models", "BubbleBeat", "features", "range", "u3c"), [2.0, -2.0]), "bad feature range u3c"),
    "dose_range_reversed": (_edit(("models", "BubbleBeat", "dose_range"), lambda r: r[::-1]), "bad dose range"),
    "slope_quantiles_short": (_set(("models", "M3a", "slope_quantiles"), {"values": [1.0, 2.0]}), "slope quantiles"),
}


@pytest.fixture(scope="module")
def shipped():
    return json.loads(SHIPPED.read_text())


REPLACE = {"not_an_object": [1, 2, 3]}                              # variants that are not the shipped document edited


def make_doc(shipped, name):
    """The variant: a copy of the shipped document with the variant's edit applied (a mutator's return value is ignored)."""
    if name in REPLACE:
        return REPLACE[name]
    d = copy.deepcopy(shipped)
    VARIANTS[name][0](d)
    return d


def test_the_shipped_file_is_valid_and_the_battery_covers_it(shipped):
    assert validate(shipped) == []
    assert shipped["schema"] == modelfile.SCHEMA
    assert sum(w is None for _, w in VARIANTS.values()) >= 5 and sum(w is not None for _, w in VARIANTS.values()) >= 30
    for name in ("M3a", "M2", "BubbleBeat"):
        assert name in shipped["models"]


@pytest.mark.parametrize("name", sorted(VARIANTS))
def test_python_validator_verdict(shipped, name):
    """Accepted or refused as listed, and a refusal names its cause (the lab reads these messages)."""
    problems = validate(make_doc(shipped, name))
    word = VARIANTS[name][1]
    if word is None:
        assert problems == [], problems
        return
    assert any(word in p for p in problems), (word, problems)
    with pytest.raises(ModelFileError, match="is not usable"):
        require_valid(make_doc(shipped, name), "x.json")


def test_the_python_loader_judges_by_the_same_rules(shipped, tmp_path):
    ok = tmp_path / "ok.json"
    ok.write_text(dump(make_doc(shipped, "without_M3a")))
    m = online.DeliveryModels.load(ok)
    assert m.names == ["BubbleBeat", "M2"] and m.default == "BubbleBeat"
    assert m.predict("BubbleBeat", 1.0, shift=0.0).ok
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps(make_doc(shipped, "unknown_feature_set")))
    with pytest.raises(ModelFileError, match="bad.json is not usable"):
        online.DeliveryModels.load(bad)


def test_a_file_that_only_has_dose_models_loads_and_predicts(shipped, tmp_path):
    f = tmp_path / "dose_only.json"
    f.write_text(dump(make_doc(shipped, "without_BubbleBeat")))
    m = online.DeliveryModels.load(f)
    assert m.names == ["M3a", "M2"] and m.default == "M3a"
    assert m.predict("M3a", 1.0).ok


def test_dump_writes_what_json_loads_back_exactly(shipped):
    again = json.loads(dump(shipped))
    assert again == shipped
    assert validate(again) == []


# ---------------------------------------------------------------------------
# opt-in: the MATLAB loader gives the same verdict on every one


def _matlab():
    exe = os.environ.get("FUS_MATLAB") or os.environ.get("MATLAB_BIN") or shutil.which("matlab")
    if not exe:
        found = sorted(glob.glob("/Applications/MATLAB_*.app/bin/matlab"))
        exe = found[-1] if found else None
    return exe


RUN = os.environ.get("FUS_TEST_MATLAB") == "1"


@pytest.mark.skipif(not (RUN and _matlab()), reason="set FUS_TEST_MATLAB=1 (needs MATLAB)")
def test_the_matlab_loader_gives_the_same_verdict_as_the_python_validator(shipped, tmp_path):
    names = sorted(VARIANTS)
    for i, name in enumerate(names):
        (tmp_path / f"v{i:02d}_{name}.json").write_text(json.dumps(make_doc(shipped, name)))
    script = (f"cd('{MAT.as_posix()}'); d = dir('{tmp_path.as_posix()}/v*.json'); "
              "for i = 1:numel(d); f = fullfile(d(i).folder, d(i).name); "
              "try; [m, msg] = load_delivery_models(f); fprintf('VERDICT %s %d | %s\\n', d(i).name, ~isempty(m), strrep(msg, newline, ' ')); "
              "catch ME; fprintf('VERDICT %s -1 | THREW %s\\n', d(i).name, ME.message); end; end")
    r = subprocess.run([_matlab(), "-batch", script], capture_output=True, text=True, timeout=600)
    got = {}
    for line in r.stdout.splitlines():
        if line.startswith("VERDICT "):
            head, _, msg = line.partition(" | ")
            _, fname, flag = head.split()
            got[fname] = (int(flag), msg)
    assert len(got) == len(names), r.stdout[-3000:] + r.stderr[-1000:]
    wrong = []
    for i, name in enumerate(names):
        flag, msg = got[f"v{i:02d}_{name}.json"]
        word = VARIANTS[name][1]
        want = int(word is None)
        if flag != want:
            wrong.append(f"{name}: MATLAB {'accepts' if flag == 1 else 'refuses' if flag == 0 else 'THROWS'} ({msg}), Python "
                         f"{'accepts' if want else 'refuses: ' + '; '.join(validate(make_doc(shipped, name)))[:200]}")
        elif word is not None and word not in msg:
            wrong.append(f"{name}: MATLAB refuses, but its message ({msg!r}) does not say {word!r}, as Python's does")
    assert not wrong, "\n".join(wrong)
