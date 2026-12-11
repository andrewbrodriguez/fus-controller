"""``delivery_models.json``: the layout of the file the readout loads (schema 2), the rules a file must meet, and the writer.

The readout's MATLAB side reads one frozen file and does no fitting: ``matlab/load_delivery_models.m`` is the judge on the
lab's computer, and :func:`validate` here applies the same rules in Python, so that a file written by
``scripts/export_delivery_models.py`` or ``scripts/fit_delivery_model.py`` is refused before it is ever copied across.
``tests/test_modelfile.py`` holds the two to the same verdict on a set of broken files (the MATLAB half runs with
``FUS_TEST_MATLAB=1``). The layout is described field by field in ``docs/newscopetool-integration/model-file.md``.

A file is acceptable when it is complete enough that nothing the readout shows or looks up can fail later, not merely when it
parses: every table is the shape its grid says and holds quantiles in order; a ``kind: "eta"`` model names a feature set the
MATLAB code implements (``feature_set``), because a file fit on other features would otherwise load and give wrong numbers.
"""

from __future__ import annotations

import json
import math
from typing import Any, Mapping

import numpy as np

SCHEMA = 2
FEATURE_SETS = ("bubblebeat_v1",)      # the feature definitions matlab/bubble_update.m and fus.bubble implement
KINDS = ("dose", "eta")                 # a table over the file's log-dose grid, or over the model's own linear predictor
LEVELS = (0.05, 0.25, 0.50, 0.75, 0.95)
TOP_LEVEL = ("requires", "dose", "grid", "models", "limits", "quantile_levels")
REQUIRES = ("f0_hz", "f0_rel_tol", "df_hz", "df_rel_tol", "min_baseline_bursts", "interleave_low")
_RECORD = ("rmse_points", "median_width90_points", "inside_90", "inside_50", "n_targets")


class ModelFileError(ValueError):
    """The file is not one the readout may use; the message lists what is wrong."""


def _num(x: Any) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def _vec(x: Any, n: int | None = None) -> np.ndarray | None:
    if not isinstance(x, (list, tuple)) or not all(_num(v) for v in x) or (n is not None and len(x) != n):
        return None
    return np.asarray(x, float)


def _text(x: Any) -> bool:
    return isinstance(x, str) and bool(x.strip())


def _texts(x: Any) -> bool:
    return isinstance(x, (list, tuple)) and len(x) > 0 and all(isinstance(s, str) for s in x)


def validate(doc: Any) -> list[str]:
    """What is wrong with ``doc`` (the decoded JSON), as a list of messages; ``[]`` when the readout may use it."""
    if not isinstance(doc, Mapping):
        return ["the file is not a JSON object"]
    if doc.get("schema") != SCHEMA:
        return [f"unsupported schema {doc.get('schema')!r}: this loader reads schema {SCHEMA}"]
    p: list[str] = []
    for f in TOP_LEVEL:
        if f not in doc:
            p.append(f"missing field {f}")
    if p:
        return p
    if not _text(doc.get("created")):
        p.append("created: missing")
    q = _vec(doc["quantile_levels"], 5)
    if q is None or not np.allclose(q, LEVELS):
        p.append(f"quantile_levels must be {list(LEVELS)}")
    r = doc["requires"]
    if not isinstance(r, Mapping) or not all(_num(r.get(k)) for k in REQUIRES):
        p.append(f"requires: needs the numbers {', '.join(REQUIRES)}")
    elif not (r["f0_hz"] > 0 and r["df_hz"] > 0 and r["f0_rel_tol"] > 0 and r["df_rel_tol"] > 0 and r["min_baseline_bursts"] >= 1):
        p.append("requires: carrier, bin width and tolerances must be positive")
    if not _texts(doc["limits"]):
        p.append("limits: needs a list of texts")
    g = _vec(doc["grid"].get("log_dose") if isinstance(doc["grid"], Mapping) else None)
    if g is None or len(g) < 2 or np.any(np.diff(g) <= 0):
        p.append("bad grid: log_dose must be finite, increasing, at least 2 points")
        return p
    rng = _vec(doc["dose"].get("range") if isinstance(doc["dose"], Mapping) else None, 2)
    if rng is None or not (rng[0] > 0 and rng[1] > rng[0]):
        p.append("dose.range must be two positive numbers, low then high")
    elif abs(math.log(rng[0]) - g[0]) > 1e-9 or abs(math.log(rng[1]) - g[-1]) > 1e-9:
        p.append("dose range does not match the grid")
    models = doc["models"]
    if not isinstance(models, Mapping) or not models:
        p.append("no models")
        return p
    for name, m in models.items():
        p += [f"model {name}: {s}" for s in _model_problems(m, g, doc)]
    return p


def _model_problems(m: Any, g: np.ndarray, doc: Mapping) -> list[str]:
    if not isinstance(m, Mapping):
        return ["not an object"]
    p: list[str] = []
    for f in ("title", "badge", "summary"):
        if not _text(m.get(f)):
            p.append(f"{f} missing")
    kind = m.get("kind", "dose")
    if kind not in KINDS:
        return p + [f"unknown kind {kind!r}"]
    if kind == "dose":
        ax = g
    else:
        ax = _vec(m.get("eta_grid"))
        if ax is None or len(ax) < 2 or np.any(np.diff(ax) <= 0):
            return p + ["bad eta grid"]
        p += _eta_problems(m)
    t = m.get("table")
    try:
        a = np.asarray(t, float)
    except (TypeError, ValueError):
        a = None
    if a is None or a.shape != (len(ax), 5) or not np.all(np.isfinite(a)) or a.min() < 0 or a.max() > 1:
        p.append(f"bad table (needs {len(ax)} rows of 5 fractions between 0 and 1)")
    elif np.any(np.diff(a, axis=1) < 0):
        p.append("quantiles cross")
    if "record" in m:
        rec = m["record"]
        d0 = rec.get("dose_only") if isinstance(rec, Mapping) else None
        if not (isinstance(rec, Mapping) and _text(rec.get("label")) and all(_num(rec.get(k)) for k in _RECORD)
                and isinstance(d0, Mapping) and _num(d0.get("rmse_points"))):
            p.append("record: needs label, " + ", ".join(_RECORD) + " and dose_only.rmse_points")
    elif "test_mice_7_8" in m:
        rec = m["test_mice_7_8"]
        if not (isinstance(rec, Mapping) and all(_num(rec.get(k)) for k in _RECORD)):
            p.append("test_mice_7_8: needs " + ", ".join(_RECORD))
    else:
        p.append("metadata: needs a record or test_mice_7_8")
    if "limits" in m and not _texts(m["limits"]):
        p.append("limits: needs a list of texts")
    if "slope_quantiles" in m:
        v = _vec(m["slope_quantiles"].get("values") if isinstance(m["slope_quantiles"], Mapping) else None, 3)
        if v is None:
            p.append("slope quantiles: needs 3 numbers")
    return p


def _eta_problems(m: Mapping) -> list[str]:
    p: list[str] = []
    if m.get("feature_set") not in FEATURE_SETS:
        p.append(f"feature_set {m.get('feature_set')!r} is not one this readout implements {list(FEATURE_SETS)}")
    c, f = m.get("coefficients"), m.get("features")
    if not (isinstance(c, Mapping) and isinstance(f, Mapping)):
        return p + ["needs coefficients and features"]
    th = _vec(c.get("theta"), 2)
    if th is None or not all(_num(c.get(k)) for k in ("beta0", "beta1", "gamma", "u_mean")):
        p.append("bad coefficients")
    if not all(_num(f.get(k)) for k in ("mu_u", "sd_u", "mu_z7", "sd_z7", "mu_z8", "sd_z8")) or \
            not all(_num(f.get(k)) and f[k] > 0 for k in ("sd_u", "sd_z7", "sd_z8")):
        p.append("bad feature constants")
    dr = _vec(m.get("dose_range"), 2)
    if dr is None or not (dr[0] > 0 and dr[1] > dr[0]):
        p.append("bad dose range")
    rg = f.get("range")
    for q in ("u3c", "dz7", "dz8"):
        x = _vec(rg.get(q) if isinstance(rg, Mapping) else None, 2)
        if x is None or x[1] < x[0]:
            p.append(f"bad feature range {q}")
    if not (_num(f.get("min_sync_bursts")) and _num(f.get("min_level_bursts")) and f["min_sync_bursts"] >= 3
            and f["min_level_bursts"] >= 1):
        p.append("bad burst counts")
    rq = f.get("requires")
    if not (isinstance(rq, Mapping) and _vec(rq.get("freq_ratios"), 2) is not None and _num(rq.get("receiver_hz"))
            and rq["receiver_hz"] > 0 and _num(rq.get("receiver_rel_tol")) and rq["receiver_rel_tol"] > 0):
        p.append("bad requirements")
    return p


def require_valid(doc: Any, what: str = "delivery_models.json") -> None:
    problems = validate(doc)
    if problems:
        raise ModelFileError(f"{what} is not usable: " + "; ".join(problems))


# -- a JSON writer that keeps numeric arrays on one line ------------------------------------------

def _fmt(v: float) -> str:
    if not math.isfinite(v):
        raise ValueError("non-finite number in delivery_models.json")
    return repr(float(v))


def dump(obj: Any, ind: int = 0) -> str:
    """JSON text with one line per number array (or per row of a table), so a 276-row table stays readable and diffable."""
    pad = "  " * ind
    if isinstance(obj, dict):
        items = [f'{pad}  {json.dumps(k)}: {dump(v, ind + 1).lstrip()}' for k, v in obj.items()]
        return "{\n" + ",\n".join(items) + f"\n{pad}}}"
    if isinstance(obj, (list, tuple, np.ndarray)):
        obj = obj.tolist() if isinstance(obj, np.ndarray) else list(obj)
        if obj and isinstance(obj[0], (list, tuple)):
            rows = [f"{pad}  [" + ",".join(_fmt(v) for v in r) + "]" for r in obj]
            return "[\n" + ",\n".join(rows) + f"\n{pad}]"
        if obj and all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in obj):
            return "[" + ",".join(_fmt(v) for v in obj) + "]"
        return "[" + ", ".join(json.dumps(v) for v in obj) + "]" if all(isinstance(v, str) for v in obj) \
            else "[\n" + ",\n".join(f"{pad}  {dump(v, ind + 1).lstrip()}" for v in obj) + f"\n{pad}]"
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return json.dumps(obj)
    if isinstance(obj, (int, np.integer)):
        return str(int(obj))
    return _fmt(obj)
