"""Refit BubbleBeat from a table of labelled targets, and write its entry for ``delivery_models.json``.

    .venv/bin/python scripts/fit_delivery_model.py --table my_targets.csv --base matlab/delivery_models.json --out new.json

**Exploratory, post hoc, like everything in ``final_model/``.** This module is the part of the readout's model that a
lab can re-run without this project's data: no acoustic zip, no histology pipeline, no ``results/`` files. Its input is
one CSV, one row per target that has a measured delivery (``data/delivery_training_targets.csv`` holds the 47 the
shipped model was fit on):

    mouse    animal id (integer). Targets of one mouse share an unknown offset in the model, so this must be right
    target   the target's id within the mouse (integer, unique per mouse)
    order    optional: the target's firing order within the mouse (informational)
    dose     the readout's dose at the target's last burst (``NMDose``; ``dose_update('dose', ...)``)
    k, n     GFP+ cells and cells counted in the target's region (0 <= k <= n, n >= 1)
    u3c      BubbleBeat's level feature at the target's last burst, as ``bubble_update`` reports it (``F.u3c``)
    dz7      BubbleBeat's two sync features at the target's last burst (``F.dz7``, ``F.dz8``)
    dz8

``u3c``, ``dz7`` and ``dz8`` are the *causal, standardised* features: each uses only the targets fired so far, and is
standardised with the constants in :data:`FEATURE_SET_V1`. ``matlab/export_training_rows.m`` writes them for a saved
NewScopeTool session with the same code the readout runs live, so what the model is fit on is what it will be shown;
the project's own 47 rows came from ``final_model/live.py`` and agree with the live code at the end of each target
(``tests/test_bubble.py``).

What a refit changes and what it cannot:

* It refits the coefficients, the ridge strengths, the dispersion, the feature ranges, the predictive-quantile table and
  the leave-one-mouse-out record (the same fitting rules as ``final_model/live.py``).
* It keeps the **feature definition** (:data:`FEATURE_SET_V1`: the standardising constants, the burst counts a feature
  waits for, the acquisition settings it requires, and the code in ``matlab/bubble_update.m``). A different feature
  would be a different ``feature_set`` and needs new MATLAB code; the loader refuses a file whose set it does not know.
* It carries the file's other models, the dose definition and the settings the dose needs over from ``--base``
  untouched (``scripts/fit_delivery_model.py``).
* Its leave-one-mouse-out record is the model's only test. Nothing is held out, and the prose limits it carries over
  from the file it replaces are not re-reviewed (the note it appends says so).
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Callable, Mapping

import numpy as np
import pandas as pd

from . import COMOD_COLS, U_TRACK_COL
from .contracts import clip_logit
from . import live

LEVELS = (0.05, 0.25, 0.50, 0.75, 0.95)
ETA_GRID = (-7.0, 4.0, 276)      # BubbleBeat's table: eta from -7 to 4 in steps of 0.04
MIN_MICE, MIN_TARGETS = 3, 20    # fewer than this and the mouse offsets and the leave-one-mouse-out record mean nothing
FEATURE_SET = "bubblebeat_v1"

# The feature definition: what bubble_update.m / fus.bubble compute, and the constants that standardise it. They came from
# the label-free feature table of all 24 mice (final_model/features.py: 143 recordings) and are fixed, not refit: a retrain
# must not move them, because rows exported from the lab's sessions are standardised with the file they were exported with.
FEATURE_SET_V1 = {
    "feature_set": FEATURE_SET,
    "mu_u": 0.9037962193821315, "sd_u": 0.058873991618605896,
    "mu_z7": 0.3490759911983303, "sd_z7": 0.15376601364464212,
    "mu_z8": 0.029749447380231317, "sd_z8": 0.016669907168114187,
    "min_sync_bursts": live.MIN_SYNC_BURSTS, "min_level_bursts": live.MIN_LEVEL_BURSTS, "eps": 1e-12,
    "requires": {"receiver_hz": 1.7e6, "receiver_rel_tol": 0.05, "freq_ratios": [2.0, 2.0], "usebl": 0},
}

TABLE_COLUMNS = ("mouse", "target", "order", "dose", "k", "n", "u3c", "dz7", "dz8")
_REQUIRED = ("mouse", "target", "dose", "k", "n", "u3c", "dz7", "dz8")


class TableError(ValueError):
    """The training table is not usable; the message lists everything wrong with it."""


# ---------------------------------------------------------------------------
# The table
# ---------------------------------------------------------------------------


def read_table(path: str | Path) -> pd.DataFrame:
    """Read and check a training table. Returns it sorted by (mouse, target), with an ``order`` column."""
    t = pd.read_csv(path, float_precision="round_trip")   # pandas' default parser can differ from the written value in the last digit
    t.columns = [str(c).strip().lower() for c in t.columns]
    return check_table(t)


def check_table(t: pd.DataFrame) -> pd.DataFrame:
    probs: list[str] = []
    miss = [c for c in _REQUIRED if c not in t.columns]
    if miss:
        raise TableError(f"missing column(s): {', '.join(miss)} (needs {', '.join(_REQUIRED)}; optional: order)")
    t = t.copy()
    if "valid" in t.columns:      # matlab/export_training_rows.m flags the rows its own checks would not trust (a blank is not a flag:
        flagged = pd.to_numeric(t["valid"], errors="coerce").to_numpy(float) == 0     # the project's own rows have no such column)
        if flagged.any():
            i = int(np.argmax(flagged))
            why = str(t["why"].iloc[i]) if "why" in t.columns else ""
            probs.append(f"{int(flagged.sum())} row(s) are flagged not valid by the session export (valid = 0), the first at row "
                         f"{i + 2}{': ' + why if why and why != 'nan' else ''}; drop them, or fix the session, before fitting")
    for c in _REQUIRED:
        v = pd.to_numeric(t[c], errors="coerce")
        bad = ~np.isfinite(v.to_numpy(float))
        if bad.any():
            probs.append(f"{c}: {int(bad.sum())} value(s) missing or not a finite number (first at row {int(np.argmax(bad)) + 2})")
        t[c] = v
    if probs:
        raise TableError("; ".join(probs))
    for c in ("mouse", "target", "k", "n"):
        if not np.allclose(t[c], np.round(t[c])):
            probs.append(f"{c} must be whole numbers")
    if (t["dose"] <= 0).any():
        probs.append("dose must be positive")
    if (t["n"] < 1).any() or (t["k"] < 0).any() or (t["k"] > t["n"]).any():
        probs.append("need 0 <= k <= n and n >= 1 (cells counted)")
    if t.duplicated(["mouse", "target"]).any():
        probs.append("(mouse, target) appears twice")
    if t["mouse"].nunique() < MIN_MICE or len(t) < MIN_TARGETS:
        probs.append(f"need at least {MIN_MICE} mice and {MIN_TARGETS} targets (have {t['mouse'].nunique()} and {len(t)})")
    if probs:
        raise TableError("; ".join(probs))
    for c in ("mouse", "target", "k", "n"):
        t[c] = np.round(t[c]).astype(np.int64)
    t = t.sort_values(["mouse", "target"]).reset_index(drop=True)
    if "order" not in t.columns or not np.isfinite(pd.to_numeric(t["order"], errors="coerce")).all():
        t["order"] = t.groupby("mouse").cumcount() + 1
    t["order"] = np.round(pd.to_numeric(t["order"])).astype(np.int64)
    return t[list(TABLE_COLUMNS) + [c for c in t.columns if c not in TABLE_COLUMNS]]


def write_table(t: pd.DataFrame, path: str | Path) -> None:
    """Write the table so that every float reads back exactly."""
    t[list(TABLE_COLUMNS)].to_csv(path, index=False, float_format="%.17g", lineterminator="\n")


def training_frame(t: pd.DataFrame) -> pd.DataFrame:
    """The frame ``final_model.live`` fits on, from a checked table."""
    k, n = t["k"].to_numpy(np.int64), t["n"].to_numpy(np.int64)
    frac = k / n
    return pd.DataFrame({
        "mouse": t["mouse"].to_numpy(int), "target": t["target"].to_numpy(int), "ord": t["order"].to_numpy(int),
        "dose": t["dose"].to_numpy(float), "log_dose": np.log(t["dose"].to_numpy(float)),
        "k": k, "n": n, "frac": frac, "y_logit_clip": clip_logit(frac),
        "u3_causal": t["u3c"].to_numpy(float), "z7_cc": t["dz7"].to_numpy(float), "z8_cc": t["dz8"].to_numpy(float),
    })


def table_from_frame(d: pd.DataFrame) -> pd.DataFrame:
    """The table for ``final_model.live.load``'s frame (the project's own rows)."""
    return pd.DataFrame({
        "mouse": d["mouse"].astype(int), "target": d["target"].astype(int), "order": d["ord"].astype(int),
        "dose": d["dose"].astype(float), "k": d["k"].astype(int), "n": d["n"].astype(int),
        "u3c": d["u3_causal"].astype(float), "dz7": d["z7_cc"].astype(float), "dz8": d["z8_cc"].astype(float),
    })


def mice_text(mice) -> str:
    m = sorted(int(x) for x in mice)
    if len(m) == 1:
        return f"Mouse {m[0]}"
    if m == list(range(m[0], m[-1] + 1)):
        return f"Mice {m[0]}-{m[-1]}"
    return "Mice " + ", ".join(str(x) for x in m)


# ---------------------------------------------------------------------------
# The fit
# ---------------------------------------------------------------------------


def norm_stats_for(c: Mapping) -> dict:
    """``final_model.live.frozen``'s ``norm_stats`` from the feature constants."""
    return dict(mu_u={U_TRACK_COL: float(c["mu_u"])}, sd_u={U_TRACK_COL: float(c["sd_u"])},
                mu_z={COMOD_COLS[0]: float(c["mu_z7"]), COMOD_COLS[1]: float(c["mu_z8"])},
                sd_z={COMOD_COLS[0]: float(c["sd_z7"]), COMOD_COLS[1]: float(c["sd_z8"])})


def null_rmse(d: pd.DataFrame) -> float:
    """Leave-one-mouse-out RMSE (logit) of predicting every held-out target with the training mean: the R^2 reference.
    Equals ``Null_no_acoustics`` in ``final_model/results/ablation_scores.csv`` on the project's 47 rows."""
    y, mice = d["y_logit_clip"].to_numpy(float), d["mouse"].to_numpy(int)
    sse = sum(float(np.sum((y[mice == m] - y[mice != m].mean()) ** 2)) for m in np.unique(mice))
    return math.sqrt(sse / len(d))


def loao_record(d: pd.DataFrame) -> dict:
    """Leave-one-mouse-out record of the live fit against dose alone, as the model's info page shows it."""
    res = {m: live.loao(d, m) for m in ("b0", "live")}
    S = live.score_table(res, null_rmse(d)).set_index("model")

    def row(name: str) -> dict:
        r = S.loc[name]
        return {"n_targets": int(r["n_targets"]), "rmse_points": float(r["rmse_points"]),
                "median_width90_points": float(r["median_width90_points"]), "inside_90": int(r["inside_90"]),
                "inside_50": int(r["inside_50"]), "logit_rmse": float(r["rmse"]), "r2": float(r["r2"]),
                "within_mouse_logit_rmse": float(r["within_rmse"]), "d_elpd_vs_dose_only": float(r["d_elpd_vs_b0"]),
                "se_d_elpd": float(r["se_d_elpd"]), "mice_better_than_dose_only": int(r["mice_better_rmse_than_b0"])}

    out = row("BubbleBeat_live")
    mice = sorted(int(m) for m in d["mouse"].unique())
    kind = f"loao_mice_{mice[0]}_{mice[-1]}" if mice == list(range(mice[0], mice[-1] + 1)) else "loao_mice_" + "_".join(map(str, mice))
    out.update(kind=kind, label=f"leave-one-mouse-out, {mice_text(mice)} (no held-out test)",
               dose_only=row("B0_linear_dose"), source="computed by final_model/retrain.py from the training table")
    return out


def eta_table(draws: dict, grid: np.ndarray, n_nominal: int, replicates: int, rng: np.random.Generator,
              blocks: int = 10) -> tuple[np.ndarray, np.ndarray]:
    """(table (G, 5), standard error (G, 5)) of the GFP+ fraction against eta: the predictive quantiles at each eta."""
    table = np.empty((len(grid), len(LEVELS)))
    se = np.empty_like(table)
    per = max(replicates // blocks, 1)
    for g, eta in enumerate(grid):
        chunks = [live.predictive_fractions(draws, float(eta), n_nominal, per, rng) for _ in range(blocks)]
        table[g] = np.quantile(np.concatenate(chunks, axis=1), LEVELS)
        se[g] = np.std([np.quantile(c, LEVELS) for c in chunks], axis=0, ddof=1) / math.sqrt(blocks)
    return table, se


INFO = {
    "title": "BubbleBeat: dose + level + sync (live refit, {mice})",
    "badge": "EXPLORATORY - POST HOC",
    "summary": "logit p = beta0 + beta1*log(dose) + level + sync. level: how closely the controller held its "
               "harmonic goal on this mouse's targets so far. sync: how the harmonic and wideband levels moved "
               "together on this target, against this mouse's earlier targets (0 for its first target, and until "
               "45 bursts). Refit causally on {n} targets of {mice} (final_model/live.py); beta-binomial counts "
               "and an unknown mouse offset make the band.",
}


def limits_text(rec: dict, dose_range, f: Mapping, baseline_text: str, n_mice: int) -> list[str]:
    """The model's limits, as the info page lists them (the numbers are the fit's own)."""
    b, d = rec, rec["dose_only"]
    return [
        "EXPLORATORY, POST HOC: BubbleBeat was chosen after the Mice 7-8 labels existed and this refit uses all "
        f"{n_mice} mice, so it has no held-out test. Leave-one-mouse-out: RMSE "
        f"{b['rmse_points']:.1f} points against {d['rmse_points']:.1f} for dose alone, {b['inside_90']}/{b['n_targets']} "
        f"inside the 90% band; on log-odds, delta elpd {b['d_elpd_vs_dose_only']:+.2f} (SE {b['se_d_elpd']:.2f}) over "
        "dose alone, which is within noise.",
        "The sync term rises with wideband events (on the older controller, targets that tripped the interlock "
        "delivered more). It is information, not something to aim for: never raise the voltage or chase wideband "
        "events to move it.",
        "Fit on the older controller's harmonic and wideband levels. NewScopeTool's NMCavH2 and NMCavWB are taken to be "
        "the same quantities x20, as the lab's ConvertOldScopeToolFiles.m converts them; not yet checked on a "
        "NewScopeTool session.",
        f"Sync is 0 for a mouse's first target and until a target has {f['min_sync_bursts']} bursts; the level term "
        f"waits for {f['min_level_bursts']} bursts past the first burst at the goal. Until then the number is the dose "
        "plus the terms that exist.",
        "Fit on end-of-target values. 'If stopped now' during a sonication is an untested extrapolation.",
        baseline_text,
        f"Valid for dose {dose_range[0]:.2f}-{dose_range[1]:.2f}, the 837 kHz carrier and bins above, NMCavH2/NMCavWB "
        "present, usebl off, FreqRatios(1:2) = [2 2] and the wideband band at 1.7 MHz (ReceiverFreq); and only inside "
        "the feature ranges it was fit on. Outside that the readout shows no number.",
        "Not a controller input: it changes neither the voltage nor the opt-in dose stop.",
    ]


_NUMERIC_LIMITS = ("EXPLORATORY", "Valid for dose")   # the limits that quote the fit's own numbers


def carried_limits(base_limits: list[str], fresh: list[str], note: str) -> list[str]:
    """The limits of a refit that has no project to ask: the base file's own, with the ones that quote the fit's numbers
    replaced by the fresh text, and a note saying what was refit and what was not re-reviewed."""
    out = list(base_limits)
    for key in _NUMERIC_LIMITS:
        new = next((s for s in fresh if s.startswith(key)), None)
        if new is None:
            continue
        i = next((j for j, s in enumerate(out) if s.startswith(key)), None)
        if i is None:
            out.append(new)
        else:
            out[i] = new
    out = [s for s in out if not s.startswith("RETRAINED")]
    out.append(note)
    return out


def fit_entry(t: pd.DataFrame, *, n_nominal: int, replicates: int, seed: int,
              limits_fn: Callable[[dict, list, Mapping, int], list[str]] | None = None, baseline_text: str = "",
              source_extra: Mapping | None = None, record: dict | None = None, features: Mapping | None = None) -> dict:
    """The ``BubbleBeat`` entry of ``delivery_models.json`` fit on the table ``t`` (from :func:`read_table`).

    ``features``: the feature constants (default :data:`FEATURE_SET_V1`). ``limits_fn(record, dose_range, features, n_mice)``:
    the info page's limit texts (default :func:`limits_text` with ``baseline_text``). ``record``: a leave-one-mouse-out record
    already computed (default: compute it here).
    """
    f = dict(FEATURE_SET_V1 if features is None else features)
    d = training_frame(t)
    fz = live.frozen(d, norm_stats_for(f))
    draws = fz.pop("_draws")
    lo, hi, n = ETA_GRID
    grid = np.linspace(lo, hi, n)
    table, se = eta_table(draws, grid, n_nominal, replicates, np.random.default_rng(seed + 1))
    rec = loao_record(d) if record is None else record
    dr = fz["fit"]["dose_range"]
    e = fz["fit"]["eta_fit_range"]
    if not (grid[0] < e[0] - 2 and grid[-1] > e[1] + 2):
        raise ValueError(f"the eta table [{grid[0]}, {grid[-1]}] does not cover the fitted predictors {e} with room to spare")
    feats = {**fz["features"], **f}   # the fit's ranges and note, over the definition's constants
    feats = {k: feats[k] for k in ("mu_u", "sd_u", "mu_z7", "sd_z7", "mu_z8", "sd_z8", "min_sync_bursts",
                                    "min_level_bursts", "eps", "range", "range_note", "requires")}
    mice = sorted(int(m) for m in d["mouse"].unique())
    info = {k: v.format(mice=mice_text(mice), n=len(d)) for k, v in INFO.items()}
    src = {"module": "final_model/retrain.py", **(dict(source_extra) if source_extra else {}),
           "n_posterior_draws": int(draws["log_phi"].size), "replicates": replicates, "seed": seed + 1}
    return {
        **info,
        "kind": "eta",
        "feature_set": f["feature_set"],
        "eta_grid": grid,
        "table": table,
        "dose_range": dr,
        "coefficients": fz["coefficients"],
        "features": feats,
        "fit": fz["fit"],
        "mc_standard_error_max_points": float(100.0 * se.max()),
        "source": src,
        "record": rec,
        "limits": limits_fn(rec, dr, f, len(mice)) if limits_fn else limits_text(rec, dr, f, baseline_text, len(mice)),
    }
