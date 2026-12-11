"""Write ``matlab/delivery_models.json``: what the NewScopeTool readout needs to turn a dose into a prediction.

    .venv/bin/python scripts/export_delivery_models.py            # ~9 min (builds each table twice: the second seed is a check)
    .venv/bin/python scripts/export_delivery_models.py --grid 40 --replicates 100   # quick, for tests

The file holds, for the two dose-only models (M3a, the pre-registered primary, and M2), the
**predictive quantiles** (q05, q25, q50, q75, q95) of the GFP+ fraction on a log-dose grid. The
MATLAB tool and ``fus.online`` only interpolate in it, so no random numbers are drawn outside this
script and the bands cannot jitter.

Source: the frozen Mice 1-6 posterior draws in ``burst_ml/results/external_m7_m8/frozen/`` (1,000
per model; SHA-256 in ``provenance.json``). The predictive is the one ``bml.loao.predict`` uses, in
numpy: for each posterior draw a new mouse's offset (M3a only), ``p = expit(beta0 + a + beta1 *
log dose)`` clipped to [1e-6, 1 - 1e-6], then ``BetaBinomial(p * phi, (1 - p) * phi, n_nominal)`` with
``n_nominal`` = 15,085 from ``provenance.json``. The frozen ``predictions.csv`` used 200 mouse offsets
per draw for M3a and one draw for M2; this table uses ``--replicates`` of each (4,000 by default), so
it is the better-resolved of the two.

The file records its own Monte-Carlo accuracy twice: ``mc_standard_error_max_points`` (replicate noise only; the
1,000 posterior draws are fixed) and ``seed_check``, the largest difference between this table and one rebuilt with
another seed. The local-simulation spec asks for 0.2 point or less.

**BubbleBeat** (first in the file, so the readout's default; exploratory, post hoc) is the causal refit in
``final_model/live.py``: its table is indexed by the linear predictor ``eta`` (``kind: "eta"``), not by dose, because
the readout adds the level and sync terms (``fus.bubble`` / ``matlab/bubble_update.m``) to
``beta0 + beta1 * log(dose)``. The predictive is ``final_model``'s (``score_heldout_mouse``: dispersion and intercept
draws, a new mouse offset), from the full-data fit's 1,000 draws. Its record is leave-one-mouse-out on Mice 1-8, from
``final_model/results/live_bubblebeat_scores.csv`` (run ``python -m final_model.live`` first); it has no held-out test.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import functools
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))  # final_model is a top-level package of the repo, not an installed one
FROZEN = ROOT / "burst_ml/results/external_m7_m8"
LIVE_SCORES = ROOT / "final_model/results/live_bubblebeat_scores.csv"
ETA_GRID = (-7.0, 4.0, 276)  # BubbleBeat's table: eta from -7 to 4 in steps of 0.04
OUT = ROOT / "matlab/delivery_models.json"
SEED = 20261209
LEVELS = (0.05, 0.25, 0.50, 0.75, 0.95)

DOSE_DEFINITION = (
    "dose = (sum over all bursts of A_j / B) / 1e4 = (n_baseline + sum over the sonicating bursts of A_j / B) / 1e4, "
    "where A_j is the sum of the linear magnitude spectrum over the 41 bins centred on the bin nearest 2*f0 "
    "(half_window_bins = 20, +/-381 Hz at 19.07 Hz bins) and B is the mean of A_j over the zero-volt baseline bursts. "
    "No logarithm, no clipping, no time integral. Equals cum_2nd_harmonic_xlsx in src/fus/extract.py."
)

MODEL_INFO = {
    "M3a": {
        "title": "M3a: log-dose + unknown mouse offset (pre-registered primary)",
        "badge": "DOSE-ONLY - TESTED ON 2 MICE",
        "summary": "logit p = beta0 + a + beta1*log(dose); a ~ N(0, sigma_a) is the unknown mouse offset; "
                   "beta-binomial counts with dispersion phi. The band covers the offset and the counting noise.",
    },
    "BubbleBeat": {
        "title": "BubbleBeat: dose + level + sync (live refit, Mice 1-8)",
        "badge": "EXPLORATORY - POST HOC",
        "summary": "logit p = beta0 + beta1*log(dose) + level + sync. level: how closely the controller held its "
                   "harmonic goal on this mouse's targets so far. sync: how the harmonic and wideband levels moved "
                   "together on this target, against this mouse's earlier targets (0 for its first target, and until "
                   "45 bursts). Refit causally on 47 targets of Mice 1-8 (final_model/live.py); beta-binomial counts "
                   "and an unknown mouse offset make the band.",
    },
    "M2": {
        "title": "M2: pooled log-dose (no mouse offset)",
        "badge": "DOSE-ONLY - TESTED ON 2 MICE",
        "summary": "logit p = beta0 + beta1*log(dose); beta-binomial counts. Scored slightly better than M3a on "
                   "Mice 7-8 and its band is narrower, but it has no model of mouse-to-mouse spread.",
    },
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def training_range() -> tuple[float, float, int]:
    d = pd.read_csv(ROOT / "results/histology/slices/doses.csv")
    s = d[(d["dose"] > 0) & (d["mouse"] <= 6)]
    return float(s["dose"].min()), float(s["dose"].max()), int(len(s))


def predictive(draws: dict, hier: bool, x: float, n_nominal: int, replicates: int,
               rng: np.random.Generator) -> np.ndarray:
    """GFP+ fraction samples at log dose ``x``: one row per posterior draw, ``replicates`` columns."""
    s = len(draws["beta1"])
    a = rng.standard_normal((s, replicates)) * draws["sigma_a"][:, None] if hier else np.zeros((s, replicates))
    p = np.clip(expit(draws["beta0"][:, None] + a + draws["beta1"][:, None] * x), 1e-6, 1 - 1e-6)
    phi = np.exp(draws["log_phi"])[:, None]
    pb = rng.beta(p * phi, (1.0 - p) * phi)
    return rng.binomial(n_nominal, pb) / n_nominal


def quantile_table(draws: dict, hier: bool, grid: np.ndarray, n_nominal: int, replicates: int,
                   rng: np.random.Generator, blocks: int = 10) -> tuple[np.ndarray, np.ndarray]:
    """(table (G, 5), standard error of each entry (G, 5)) from ``blocks`` independent replicate blocks.

    The standard error is the replicate noise only: every block reuses the same posterior draws, so the
    error from having 1,000 draws (not more) is not in it. ``test_online_dose.py`` bounds that against the
    frozen ``predictions.csv``, which is the other 1,000-draw summary.
    """
    table = np.empty((len(grid), len(LEVELS)))
    se = np.empty_like(table)
    per = max(replicates // blocks, 1)
    for g, x in enumerate(grid):
        chunks = [predictive(draws, hier, x, n_nominal, per, rng) for _ in range(blocks)]
        table[g] = np.quantile(np.concatenate(chunks, axis=1), LEVELS)
        se[g] = np.std([np.quantile(c, LEVELS) for c in chunks], axis=0, ddof=1) / math.sqrt(blocks)
    return table, se


def test_record() -> dict:
    s = pd.read_csv(FROZEN / "scored_targets.csv")
    out = {}
    for m, name in (("m1", "no dose"), ("m2", "M2"), ("m3a", "M3a")):
        r = s[s["model"] == m]
        err = 100.0 * (r["pred_median"] - r["frac"])
        out[m] = {
            "label": name, "n_targets": int(len(r)),
            "rmse_points": float(np.sqrt(np.mean(err ** 2))),
            "median_width90_points": float(100.0 * np.median(r["q95"] - r["q05"])),
            "inside_50": int(((r["frac"] >= r["q25"]) & (r["frac"] <= r["q75"])).sum()),
            "inside_90": int(((r["frac"] >= r["q05"]) & (r["frac"] <= r["q95"])).sum()),
        }
    return out


def baseline_limit() -> str:
    """The shared-baseline caveat, with the Stage 0 numbers when ``results/online_dose/summary.json`` exists.

    The controller records zero-volt bursts once per SONICATE press, before the press's first target, and the readout
    divides each target's dose by the baseline of that target's own press. A target with a press of its own therefore has
    its own baseline, as in training; targets 2 onward of a longer press share the first target's. Only log-dose figures
    are quoted: they do not depend on this table, so exporting and re-running Stage 0 in either order gives the same
    sentence.
    """
    text = ("Each target's dose is divided by the zero-volt baseline the controller recorded before the SONICATE press that "
            "fired it (once per press, before the press's first target). A target that has a press of its own has its own "
            "baseline, as in the training data; targets 2 onward of a longer press share the first target's, while the "
            "models were fit with each target's own.")
    summary = ROOT / "results/online_dose/summary.json"
    if summary.exists():
        j = json.loads(summary.read_text())
        text += (f" For such targets, on {j['t04_n_compared']} later targets of the saved recordings the first target's "
                 f"baseline moved the dose by a median of {j['t04_median_abs_delta_log']:.3f} and at most "
                 f"{j['t04_max_abs_delta_log']:.3f} in log units (Stage 0, results/online_dose/).")
    return text


def limits(rec: dict, lo: float, hi: float, n_train: int) -> list[str]:
    a, n = rec["m3a"], rec["m3a"]["n_targets"]
    return [
        "Dose-only: the readout knows the running second-harmonic dose and nothing else about the mouse.",
        f"Fit on {n_train} targets of Mice 1-6 (AAV9, 837 kHz). Tested once on {n} targets of Mice 7-8: "
        f"{a['inside_90']}/{n} inside the 90% band (the no-dose model also scored {rec['m1']['inside_90']}/{n}); "
        f"RMSE {a['rmse_points']:.1f} points against {rec['m1']['rmse_points']:.1f} for no dose.",
        "For a mouse it has not seen, expect an error of about 17 points (leave-one-mouse-out, 8 mice) and a 90% "
        f"band about {a['median_width90_points']:.0f} points wide. A mouse's overall level (7-36% GFP+ at dose 1) is "
        "unknown, nothing acoustic predicts it, and the band does not narrow during a session.",
        "Fit on end-of-target doses. 'If stopped now' during a sonication is an untested extrapolation.",
        baseline_limit(),
        f"Valid for dose {lo:.2f}-{hi:.2f}, an 837 kHz carrier, 19.07 Hz bins and no interleaved bursts. Outside "
        "that the readout shows no prediction.",
        "Not tested: AAV.CPP16 (Mice 13-24), other carriers, other controllers, doses outside the range.",
        "The wideband / ultraharmonic / subharmonic count is information only. It is not an input to anything "
        "and does not say whether tissue was damaged.",
    ]


def bubblebeat_record() -> dict:
    """Leave-one-mouse-out on Mice 1-8 (``final_model/live.py``), for the info page: BubbleBeat live, dose alone and
    BubbleBeat as fitted, under the same folds and seeds."""
    t = pd.read_csv(LIVE_SCORES).set_index("model")

    def row(name: str) -> dict:
        r = t.loc[name]
        return {"n_targets": int(r["n_targets"]), "rmse_points": float(r["rmse_points"]),
                "median_width90_points": float(r["median_width90_points"]), "inside_90": int(r["inside_90"]),
                "inside_50": int(r["inside_50"]), "logit_rmse": float(r["rmse"]), "r2": float(r["r2"]),
                "within_mouse_logit_rmse": float(r["within_rmse"]), "d_elpd_vs_dose_only": float(r["d_elpd_vs_b0"]),
                "se_d_elpd": float(r["se_d_elpd"]), "mice_better_than_dose_only": int(r["mice_better_rmse_than_b0"])}

    out = row("BubbleBeat_live")
    out.update(kind="loao_mice_1_8", label="leave-one-mouse-out, Mice 1-8 (no held-out test)",
               dose_only=row("B0_linear_dose"), as_fitted=row("BubbleBeat_as_fitted"),
               source=str(LIVE_SCORES.relative_to(ROOT)))
    return out


def bubblebeat_limits(rec: dict, dose_range: list, fz: dict) -> list[str]:
    b, d = rec, rec["dose_only"]
    f = fz["features"]
    return [
        "EXPLORATORY, POST HOC: BubbleBeat was chosen after the Mice 7-8 labels existed and this refit uses all 8 mice, "
        "so it has no held-out test. Leave-one-mouse-out: RMSE "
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
        baseline_limit(),
        f"Valid for dose {dose_range[0]:.2f}-{dose_range[1]:.2f}, the 837 kHz carrier and bins above, NMCavH2/NMCavWB "
        "present, usebl off, FreqRatios(1:2) = [2 2] and the wideband band at 1.7 MHz (ReceiverFreq); and only inside "
        "the feature ranges it was fit on. Outside that the readout shows no number.",
        "Not a controller input: it changes neither the voltage nor the opt-in dose stop.",
    ]


def eta_table(draws: dict, grid: np.ndarray, n_nominal: int, replicates: int, rng: np.random.Generator,
              blocks: int = 10) -> tuple[np.ndarray, np.ndarray]:
    """(table (G, 5), standard error (G, 5)) of the GFP+ fraction against eta, as :func:`quantile_table`."""
    from final_model.live import predictive_fractions
    table = np.empty((len(grid), len(LEVELS)))
    se = np.empty_like(table)
    per = max(replicates // blocks, 1)
    for g, eta in enumerate(grid):
        chunks = [predictive_fractions(draws, float(eta), n_nominal, per, rng) for _ in range(blocks)]
        table[g] = np.quantile(np.concatenate(chunks, axis=1), LEVELS)
        se[g] = np.std([np.quantile(c, LEVELS) for c in chunks], axis=0, ddof=1) / math.sqrt(blocks)
    return table, se


@functools.lru_cache(maxsize=1)
def _frozen() -> dict:
    """The full-data live fit (deterministic: its own seed), once per process; the seed check reuses it."""
    from final_model.live import frozen
    return frozen()


def build_bubblebeat(n_nominal: int, replicates: int, seed: int) -> dict:
    fz = dict(_frozen())
    draws = fz.pop("_draws")
    lo, hi, n = ETA_GRID
    grid = np.linspace(lo, hi, n)
    table, se = eta_table(draws, grid, n_nominal, replicates, np.random.default_rng(seed + 1))
    rec = bubblebeat_record()
    dr = fz["fit"]["dose_range"]
    e = fz["fit"]["eta_fit_range"]
    assert grid[0] < e[0] - 2 and grid[-1] > e[1] + 2, (grid[[0, -1]], e)
    return {
        **MODEL_INFO["BubbleBeat"],
        "kind": "eta",
        "eta_grid": grid,
        "table": table,
        "dose_range": dr,
        "coefficients": fz["coefficients"],
        "features": fz["features"],
        "fit": fz["fit"],
        "mc_standard_error_max_points": float(100.0 * se.max()),
        "source": {"module": "final_model/live.py", "scores": rec["source"], "n_posterior_draws": int(draws["log_phi"].size),
                   "replicates": replicates, "seed": seed + 1},
        "record": rec,
        "limits": bubblebeat_limits(rec, dr, fz),
    }


# -- a JSON writer that keeps numeric arrays on one line ------------------------------------------

def _num(v: float) -> str:
    if not math.isfinite(v):
        raise ValueError("non-finite number in delivery_models.json")
    return repr(float(v))


def dump(obj, ind: int = 0) -> str:
    pad = "  " * ind
    if isinstance(obj, dict):
        items = [f'{pad}  {json.dumps(k)}: {dump(v, ind + 1).lstrip()}' for k, v in obj.items()]
        return "{\n" + ",\n".join(items) + f"\n{pad}}}"
    if isinstance(obj, (list, tuple, np.ndarray)):
        obj = obj.tolist() if isinstance(obj, np.ndarray) else list(obj)
        if obj and isinstance(obj[0], (list, tuple)):
            rows = [f"{pad}  [" + ",".join(_num(v) for v in r) + "]" for r in obj]
            return "[\n" + ",\n".join(rows) + f"\n{pad}]"
        if obj and all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in obj):
            return "[" + ",".join(_num(v) for v in obj) + "]"
        return "[" + ", ".join(json.dumps(v) for v in obj) + "]" if all(isinstance(v, str) for v in obj) \
            else "[\n" + ",\n".join(f"{pad}  {dump(v, ind + 1).lstrip()}" for v in obj) + f"\n{pad}]"
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return json.dumps(obj)
    if isinstance(obj, (int, np.integer)):
        return str(int(obj))
    return _num(obj)


SEED_CHECK = 777
SEED_CHECK_CRITERION_POINTS = 0.2


def build(grid_n: int, replicates: int, seed: int = SEED, check_seed: int | None = SEED_CHECK) -> dict:
    prov = json.loads((FROZEN / "provenance.json").read_text())
    n_nominal = int(prov["n_nominal"])
    lo, hi, n_train = training_range()
    grid = np.linspace(math.log(lo), math.log(hi), grid_n)
    rng = np.random.default_rng(seed)
    rec = test_record()
    models, mc_max = {}, {}
    for key, name, hier in (("m3a", "M3a", True), ("m2", "M2", False)):
        path = FROZEN / "frozen" / f"samples_{key}.npz"
        z = np.load(path)
        draws = {k: np.asarray(z[k], float) for k in z.files}
        table, se = quantile_table(draws, hier, grid, n_nominal, replicates, rng)
        # beta1's interval comes from the full-data fit (all posterior samples), not the 1,000 thinned draws
        post = pd.read_csv(ROOT / "burst_ml/results/posterior_summary.csv")
        row = post[(post["model"] == key) & (post["param"] == "beta1")].iloc[0]
        beta = np.array([row["q05"], row["q50"], row["q95"]])
        thinned = np.quantile(draws["beta1"], (0.05, 0.50, 0.95))
        assert np.all(np.abs(beta - thinned) < 0.06), (key, beta, thinned)
        mc_max[name] = float(100.0 * se.max())
        models[name] = {
            **MODEL_INFO[name],
            "kind": "dose",
            "table": table,
            "slope_quantiles": {"levels": [0.05, 0.50, 0.95], "values": beta,
                                "source": "burst_ml/results/posterior_summary.csv (full-data fit, 35 targets)",
                                "thinned_draws_values": thinned},
            "mc_standard_error_max_points": mc_max[name],
            "source": {"samples": str(path.relative_to(ROOT)), "sha256": sha256(path),
                       "sha256_in_provenance": prov["frozen_samples_sha256"][key],
                       "n_posterior_draws": int(len(draws["beta1"])), "replicates": replicates},
            "test_mice_7_8": rec[key],
        }
        assert models[name]["source"]["sha256"] == models[name]["source"]["sha256_in_provenance"], key
    bub = build_bubblebeat(n_nominal, replicates, seed)  # its own generator: M3a and M2 are as before
    mc_max["BubbleBeat"] = bub["mc_standard_error_max_points"]
    models = {"BubbleBeat": bub, **models}  # first in the file: the readout's default
    try:
        head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception:  # not a checkout
        head = ""
    doc = {
        "schema": 1,
        "created": dt.date.today().isoformat(),
        "git_head": head,
        "script": "scripts/export_delivery_models.py",
        "dose_definition": DOSE_DEFINITION,
        "requires": {"f0_hz": 837000.0, "f0_rel_tol": 0.01, "df_hz": 19.0735, "df_rel_tol": 0.01,
                     "min_baseline_bursts": 3, "interleave_low": 0.0},
        "dose": {"half_window_bins": 20, "scale": 10000.0, "n_baseline_offset": 5,
                 "range": [lo, hi], "range_source": "results/histology/slices/doses.csv, sonicated targets of Mice 1-6",
                 "n_training_targets": n_train},
        "n_nominal": n_nominal,
        "quantile_levels": list(LEVELS),
        "grid": {"n": grid_n, "log_dose": grid, "seed": seed, "replicates_per_draw": replicates},
        "models": models,
        "limits": limits(rec, lo, hi, n_train),
        "test_record_note": "Mice 7-8 scored once on 2026-11-29 (burst_ml/results/external_m7_m8/); RMSE and widths "
                            "recomputed from scored_targets.csv.",
        "seed_check": None,
    }
    if check_seed:
        other = build(grid_n, replicates, seed=check_seed, check_seed=None)
        diff = {m: float(100.0 * np.abs(np.asarray(models[m]["table"]) - np.asarray(other["models"][m]["table"])).max())
                for m in models}
        doc["seed_check"] = {"seed": check_seed, "max_abs_difference_points": diff,
                             "criterion_points": SEED_CHECK_CRITERION_POINTS,
                             "met": bool(max(diff.values()) <= SEED_CHECK_CRITERION_POINTS)}
    return doc


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--grid", type=int, default=200)
    ap.add_argument("--replicates", type=int, default=4000)
    ap.add_argument("--check-seed", type=int, default=SEED_CHECK, help="rebuild with this seed and record the largest difference (0: skip)")
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    doc = build(a.grid, a.replicates, check_seed=a.check_seed or None)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(dump(doc) + "\n")
    json.loads(a.out.read_text())  # must parse
    print(f"wrote {a.out.relative_to(ROOT) if a.out.is_relative_to(ROOT) else a.out} "
          f"({a.out.stat().st_size / 1e3:.0f} kB); MC standard error max: "
          + ", ".join(f"{m} {v:.2f} pt" for m, v in {k: v['mc_standard_error_max_points'] for k, v in doc['models'].items()}.items()))
    sc = doc["seed_check"]
    if sc:
        print(f"second seed {sc['seed']}: largest difference "
              + ", ".join(f"{m} {v:.3f} pt" for m, v in sc["max_abs_difference_points"].items())
              + f" (criterion {sc['criterion_points']} pt: {'met' if sc['met'] else 'NOT MET'})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
