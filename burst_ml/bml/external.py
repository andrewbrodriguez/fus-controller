"""External test: predict Mice 7-8 from the Mice 1-6 fits, then score once they are measured.

Plan and rules: ``burst_ml/plan_external.md`` (committed with the predictions, before any
Mouse 7 or 8 section was measured). From ``burst_ml/``::

    .venv/bin/python -m bml.external predict   # freeze the fits, write predictions (run once)
    .venv/bin/python -m bml.external score     # after Mice 7-8 are in the labels CSV

``predict`` reads the full-data fits that ``bml.run`` left in ``cache/samples_<model>.npz``
(all 35 sonicated targets of Mice 1-6), thins each to the 1,000 draws ``loao.predict`` uses,
and saves those draws to ``results/external_m7_m8/frozen/``. That folder is committed, so the
score uses exactly the draws that made the predictions; refitting later cannot change them.
Each held-out mouse gets its own fresh animal effect, as in the LOAO folds.

Doses come from ``cache/recordings.csv`` (the lab's cumulative 2nd harmonic per recording;
TargetN = position N for Mice 7 and 8). Before measurement the neuron count ``n`` of each
target is unknown, so the predicted fractions use ``N_NOMINAL``, the median per-target ΣNeuN
of Mice 1-6. At that size the interval is set by the overdispersion and the animal effect,
not by binomial noise. ``score`` recomputes everything with the measured ``n``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from . import CACHE, LABELS, REPO, RESULTS
from .data import constants, design, load_bursts
from .loao import calibration

HELD_OUT = (7, 8)
TRAIN = (1, 2, 3, 4, 5, 6)
ORDER = ["m1", "m2", "m3a", "m3b", "m4", "m5a", "m5b"]
PRIMARY = "m3a"
OUT = RESULTS / "external_m7_m8"
FROZEN = OUT / "frozen"
MAX_DRAWS = 1000       # what loao.predict thins to
N_A = 200
SEED = 0

#: Region pairs (burst_ml/plan_external.md, secondary 3): T1-T3 on the animal's right.
#: Each is (lower, higher) as predicted from Mice 1-6 (results/histology/region/).
PAIRS = {"T1 vs T4 (anterior striatum, right vs left)": (1, 4),
         "T6 vs T3 (thalamus, left vs right)": (6, 3)}


def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _labels_digest(labels: Path = LABELS) -> str:
    """SHA-256 of the Mice 1-6 rows of the labels CSV (the fits' training data)."""
    d = pd.read_csv(labels)
    d = d[d.mouse.isin(TRAIN)].sort_values(["mouse", "target"])
    return hashlib.sha256(d.to_csv(index=False).encode()).hexdigest()


def _thin(samples: dict, max_draws: int = MAX_DRAWS) -> dict:
    """The evenly spaced draws ``loao.predict`` keeps; ``z`` (per training animal) dropped."""
    S = len(next(iter(samples.values())))
    idx = np.unique(np.linspace(0, S - 1, min(max_draws, S)).round().astype(int))
    return {k: np.asarray(v)[idx] for k, v in samples.items() if k != "z"}


def held_out_doses() -> pd.DataFrame:
    """mouse, target, dose for Mice 7-8 from the burst cache's recording table."""
    r = pd.read_csv(CACHE / "recordings.csv")
    r = r[r.mouse.isin(HELD_OUT) & r.recording.str.fullmatch(r"Target[1-6]")].copy()
    r["target"] = r.recording.str[-1].astype(int)
    out = r[["mouse", "target", "dose"]].sort_values(["mouse", "target"]).reset_index(drop=True)
    if len(out) != 6 * len(HELD_OUT):
        raise ValueError(f"expected 6 targets per held-out mouse, got {len(out)} rows")
    return out


def held_out_design(labels: pd.DataFrame) -> dict:
    """Design dict (``bml.data``) for rows of ``labels`` (mouse, target, k, n, dose)."""
    bursts = load_bursts()
    return design(labels, bursts, constants(bursts))


def _one_mouse(d: dict, mouse: int) -> dict:
    from .data import subset
    return subset(d, d["mouse"] == mouse)


def _predict_rows(model: str, samples: dict, d: dict, observed: bool) -> tuple[list, list]:
    """Per-mouse joint elpd rows and per-target interval rows for one model."""
    from .loao import predict
    from .models import MODELS

    folds, targets = [], []
    for mouse in HELD_OUT:
        dm = _one_mouse(d, mouse)
        pred = predict(MODELS[model], samples, dm, n_a=N_A, seed=SEED + mouse)
        folds.append({"model": model, "mouse": mouse, "elpd": pred["joint"]})
        frac = pred["frac"]
        for i in range(len(dm["k"])):
            f = frac[:, i]
            row = {"model": model, "mouse": mouse, "target": int(dm["target"][i]),
                   "dose": float(dm["dose"][i]), "n": int(dm["n"][i]),
                   "pred_median": float(np.median(f)),
                   **{f"q{q:02d}": float(np.percentile(f, q)) for q in (5, 25, 75, 95)}}
            if observed:
                obs = dm["k"][i] / dm["n"][i]
                row.update(k=int(dm["k"][i]), frac=float(obs), lpd=float(pred["pointwise"][i]),
                           pit=float(((f < obs).sum() + 0.5 * (f == obs).sum()) / len(f)))
            targets.append(row)
    return folds, targets


# ---------------------------------------------------------------------------------------------
# predict
# ---------------------------------------------------------------------------------------------


def cmd_predict(force: bool = False) -> None:
    if (OUT / "predictions.csv").exists() and not force:
        raise SystemExit(f"{OUT / 'predictions.csv'} exists: predictions are made once. "
                         "--force only before they are committed.")
    labels_6 = pd.read_csv(LABELS)
    if set(labels_6.mouse) & set(HELD_OUT):
        raise SystemExit("the labels CSV already holds Mice 7-8: too late to predict them")
    sonicated = labels_6[labels_6.mouse.isin(TRAIN) & (labels_6.n_sonications > 0)]
    n_nominal = int(round(sonicated["cells"].median()))

    FROZEN.mkdir(parents=True, exist_ok=True)
    frozen = {}
    for m in ORDER:
        src = CACHE / f"samples_{m}.npz"
        if not src.exists():
            raise SystemExit(f"{src} missing: run `python -m bml.run` first")
        thinned = _thin(dict(np.load(src)))
        np.savez(FROZEN / f"samples_{m}.npz", **thinned)
        frozen[m] = thinned

    labels = held_out_doses().assign(k=0, n=n_nominal)
    d = held_out_design(labels)
    rows = []
    for m in ORDER:
        _, t = _predict_rows(m, frozen[m], d, observed=False)
        rows += t
    pred = pd.DataFrame(rows).drop(columns="n")
    pred["rank_pred"] = (pred.groupby(["model", "mouse"]).pred_median
                         .rank(ascending=False, method="first").astype(int))
    pred.round(4).to_csv(OUT / "predictions.csv", index=False)

    slope, levels = shared_slope_levels(labels_6[labels_6.mouse.isin(TRAIN)])
    git = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True,
                         cwd=REPO).stdout.strip()
    provenance = {
        "made": pd.Timestamp.now().isoformat(timespec="seconds"),
        "git_head_when_made": git,
        "labels_csv": str(LABELS.relative_to(REPO)),
        "labels_mice_1_6_sha256": _labels_digest(),
        "n_nominal": n_nominal,
        "s4_shared_slope": slope,
        "s4_levels_mice_1_6": {str(m): v for m, v in levels.items()},
        "n_a": N_A, "seed": SEED, "max_draws": MAX_DRAWS,
        "frozen_samples_sha256": {m: _sha(FROZEN / f"samples_{m}.npz") for m in ORDER},
    }
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    log(f"wrote {OUT / 'predictions.csv'} ({len(pred)} rows), frozen draws, provenance")
    show = pred[pred.model == PRIMARY][["mouse", "target", "dose", "pred_median", "q05",
                                        "q25", "q75", "q95", "rank_pred"]]
    print(show.round(3).to_string(index=False))


# ---------------------------------------------------------------------------------------------
# score
# ---------------------------------------------------------------------------------------------


def _check_frozen() -> dict:
    prov = json.loads((OUT / "provenance.json").read_text())
    samples = {}
    for m in ORDER:
        path = FROZEN / f"samples_{m}.npz"
        if _sha(path) != prov["frozen_samples_sha256"][m]:
            raise SystemExit(f"{path} does not match provenance.json: the frozen fits changed")
        samples[m] = dict(np.load(path))
    if _labels_digest() != prov["labels_mice_1_6_sha256"]:
        log("note: the Mice 1-6 labels have changed since the predictions were made. The "
            "score still uses the frozen fits; report the change.")
    return samples, prov


def contrasts(targets: pd.DataFrame, beta1: float) -> pd.DataFrame:
    """Dose-adjusted region contrasts within each held-out mouse (plan, secondary 3).

    ``logit(frac_hi) - logit(frac_lo) - beta1*(log dose_hi - log dose_lo)``: positive means
    the predicted-higher target delivered more than its dose explains. The mouse offset
    cancels, so no fit to Mice 7-8 is needed."""
    from scipy.special import logit

    rows = []
    for mouse, g in targets.groupby("mouse"):
        g = g.set_index("target")
        for name, (lo, hi) in PAIRS.items():
            f = g.frac.clip(1e-4, 1 - 1e-4)
            c = (logit(f[hi]) - logit(f[lo])
                 - beta1 * (np.log(g.dose[hi]) - np.log(g.dose[lo])))
            rows.append({"mouse": mouse, "pair": name, "lower": f"T{lo}", "higher": f"T{hi}",
                         "adjusted_logit_diff": round(float(c), 3), "as_predicted": bool(c > 0)})
    return pd.DataFrame(rows)


EPS = 1e-3   # as in scripts/mouse_effect.py


def _logit(p):
    p = np.clip(np.asarray(p, float), EPS, 1 - EPS)
    return np.log(p / (1 - p))


def shared_slope_levels(labels: pd.DataFrame) -> tuple[float, dict]:
    """``scripts/mouse_effect.py``'s fit on the sonicated targets of ``labels``: logit(ΣGFP+ ÷
    ΣNeuN) = mouse offset + slope·log dose, least squares. Returns (slope, {mouse: offset})."""
    s = labels[labels.dose > 0]
    x, y = np.log(s.dose.values), _logit(s.gfp_cells / s.cells)
    mice = sorted(s.mouse.unique())
    X = np.column_stack([(s.mouse.values == m).astype(float) for m in mice] + [x])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    return float(b[-1]), {int(m): float(v) for m, v in zip(mice, b[:-1])}


def held_out_levels(targets: pd.DataFrame, slope: float) -> dict:
    """Plan S4: each held-out mouse's offset under the frozen shared slope (mean residual)."""
    return {int(m): float(np.mean(_logit(g.frac) - slope * np.log(g.dose)))
            for m, g in targets.groupby("mouse")}


def verdicts(comp, cal, targets, con, levels, prov) -> pd.DataFrame:
    """One row per pre-registered question (plan_external.md), with the value and its reading."""
    from scipy.stats import spearmanr

    def delta(base, model):
        r = comp[(comp.base == base) & (comp.model == model)].iloc[0]
        return [r[f"delta_m{k}"] for k in HELD_OUT]

    m3a = targets[targets.model == PRIMARY]
    rows = []
    d = delta("m1", PRIMARY)
    rows.append(("P1 dose predicts in a new mouse", f"M3a - M1: {d[0]:+.2f} (M7), {d[1]:+.2f} (M8)",
                 "supported" if min(d) > 0 else "not supported"))
    c = cal[cal.model == PRIMARY].iloc[0]
    n90 = int(((m3a.frac >= m3a.q05) & (m3a.frac <= m3a.q95)).sum())
    n50 = int(((m3a.frac >= m3a.q25) & (m3a.frac <= m3a.q75)).sum())
    rows.append(("P2 intervals honest", f"{n50}/12 in 50%, {n90}/12 in 90%, mean PIT {c.mean_pit:.2f}",
                 "calibrated" if n90 >= 9 else "not calibrated"))
    rho = {m: spearmanr(g.dose, g.frac)[0] for m, g in m3a.groupby("mouse")}
    rows.append(("P3 dose orders targets", ", ".join(f"M{m} rho {r:+.2f}" for m, r in rho.items()),
                 "supported" if min(rho.values()) > 0 else "not supported"))
    beat = [m for m in ("m4", "m5a", "m5b") if min(delta(PRIMARY, m)) > 0]
    rows.append(("S1 burst record adds nothing",
                 "; ".join(f"{m} {delta(PRIMARY, m)[0]:+.2f}/{delta(PRIMARY, m)[1]:+.2f}"
                           for m in ("m4", "m5a", "m5b")),
                 "replicated" if not beat else f"positive in both mice: {', '.join(beat)} (refit at 8)"))
    pit = {(int(r.mouse), int(r.target)): r.pit for r in m3a.itertuples()}
    hi = [pit[(7, 3)], pit[(8, 2)]]
    sat = ("over-flattens" if min(hi) > 0.9 else "saturates harder" if max(hi) < 0.1
           else "neither")
    d = delta(PRIMARY, "m3b")
    rows.append(("S2 saturation", f"M3b - M3a {d[0]:+.2f}/{d[1]:+.2f}; PIT M7 T3 {hi[0]:.2f}, "
                 f"M8 T2 {hi[1]:.2f}", sat))
    for r in con.itertuples():
        rows.append((f"S3 M{r.mouse} {r.pair}", f"{r.adjusted_logit_diff:+.2f}",
                     "as predicted" if r.as_predicted else "not as predicted"))
    lo, hi_ = min(prov["s4_levels_mice_1_6"].values()), max(prov["s4_levels_mice_1_6"].values())
    side = {m: ("above" if v > hi_ else "below" if v < lo else "inside") for m, v in levels.items()}
    rows.append(("S4 mouse level vs Mice 1-6", ", ".join(
        f"M{m} {v:+.2f} ({side[m]}; range {lo:+.2f} to {hi_:+.2f})" for m, v in levels.items()),
        "hint of a day effect" if len(set(side.values())) == 1 and "inside" not in side.values()
        else "no hint"))
    return pd.DataFrame(rows, columns=["question", "value", "reading"])


def cmd_score() -> None:
    samples, prov = _check_frozen()
    labels = pd.read_csv(LABELS)
    held = labels[labels.mouse.isin(HELD_OUT) & (labels.n_sonications > 0)]
    if set(held.mouse) != set(HELD_OUT):
        raise SystemExit(f"labels for Mice {HELD_OUT} not in {LABELS} yet")
    doses = held_out_doses()
    check = held.merge(doses, on=["mouse", "target"], suffixes=("", "_rec"))
    if not np.allclose(check.dose, check.dose_rec, atol=1e-3):
        raise SystemExit("labels CSV doses disagree with the recordings")
    lab = held.rename(columns={"gfp_cells": "k", "cells": "n"})[["mouse", "target", "k", "n",
                                                                 "dose"]]
    d = held_out_design(lab)

    folds, targets = [], []
    for m in ORDER:
        f, t = _predict_rows(m, samples[m], d, observed=True)
        folds += f
        targets += t
    folds, targets = pd.DataFrame(folds), pd.DataFrame(targets)

    wide = folds.pivot(index="model", columns="mouse", values="elpd")
    rows = []
    for base in (PRIMARY, "m1"):
        for m in ORDER:
            diff = wide.loc[m] - wide.loc[base]
            rows.append({"base": base, "model": m, "elpd": float(wide.loc[m].sum()),
                         **{f"delta_m{k}": float(diff[k]) for k in HELD_OUT},
                         "delta": float(diff.sum()), "positive_in_both": bool((diff > 0).all())})
    comp = pd.DataFrame(rows)

    cal = calibration(targets)
    beta1 = float(np.median(samples[PRIMARY]["beta1"]))
    con = contrasts(targets[targets.model == PRIMARY], beta1)
    levels = held_out_levels(targets[targets.model == PRIMARY], prov["s4_shared_slope"])
    ver = verdicts(comp, cal, targets, con, levels, prov)

    folds.to_csv(OUT / "scores.csv", index=False)
    targets.round(4).to_csv(OUT / "scored_targets.csv", index=False)
    comp.round(3).to_csv(OUT / "comparison.csv", index=False)
    cal.round(3).to_csv(OUT / "calibration.csv", index=False)
    con.to_csv(OUT / "contrasts.csv", index=False)
    ver.to_csv(OUT / "verdicts.csv", index=False)
    print(comp.round(2).to_string(index=False))
    print(cal.round(3).to_string(index=False))
    print(con.to_string(index=False))
    print(ver.to_string(index=False))


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("predict")
    p.add_argument("--force", action="store_true")
    sub.add_parser("score")
    a = ap.parse_args(argv)
    if a.cmd == "predict":
        cmd_predict(a.force)
    else:
        cmd_score()


if __name__ == "__main__":
    main()
