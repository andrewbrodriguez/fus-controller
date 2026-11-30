"""Nested check of final_model's sideband-sync features. DESIGN FIXED BEFORE THE FIRST RUN (2026-11-29).

Saved here as a module afterwards. The analysis is the one first run from a scratch file and reproduces its numbers; only
the plumbing changed (paths, no module-level globals, CSV output, tests).

    .venv/bin/python -m final_model.nested_check      # about 2 s; writes results/nested_check_A.csv and _B.csv

Question. Does a held-out gain over log dose survive when the feature is *selected inside the training folds*
from a pool that includes the sync features, instead of being picked after looking at all eight mice?

Outcome. Within-mouse logit GFP+ fraction, y = logit((k + .5) / (n + 1)), and log dose ``ld``, for the 47 sonicated
targets of Mice 1-8. Within each mouse y, ld and every candidate are centred on that mouse's mean, so a mouse's
level is never predicted: this is the within-mouse part of final_model (its animal-level ``u3`` term is not tested).
Model. Least squares on the centred data of the training mice, one pooled slope per regressor:
'dose only' = y ~ ld, 'dose + c' = y ~ ld + c. Score = RMSE of the held-out mouse's centred y, pooled over mice.

A (primary). Outer: hold one mouse out (8 folds). Inner, on the other 7 mice only: pick the candidate c with the
lowest leave-one-mouse-out RMSE of 'dose + c'. Score that c on the outer mouse. Gain = RMSE(dose only) -
RMSE(dose + chosen). Null of the whole procedure: permute the within-mouse residuals of y after dose (features left
alone, so their correlations and their relation to dose are kept), rerun everything; 300 draws, fixed seed;
p = share of null gains >= the observed gain.
Three pools: ALL = the 33 level/shape features of the 11/18 nested screen + final_model's 8 (dz1-dz8);
DZ = dz1-dz8 (final_model's own family); OLD = the 33.
Reading, fixed in advance: gain > 0 and p <= 0.05 -> the gain survives selection; gain <= 0 or p > 0.10 -> it does
not; otherwise inconclusive.

B (secondary). Select on Mice 1-6 only (inner leave-one-mouse-out over the six), fit on the six, score Mice 7 and 8
separately, within-mouse RMSE against dose only. Reading: replicates if dz7 or dz8 is chosen AND 'dose + chosen'
beats dose only in both mice.

Check on the code: OLD on Mice 1-6 must reproduce the 11/18 screen re-run earlier on 11/29
(dose only 0.927, dose + inner-selected 1.000, picks logmean_wb x3, log_h2_top10 x2, frac_bb>1.1).

Scope. This tests the choice of *feature* only. It does not test the search over model forms (M6-M13), the ridge
settings, the animal-level ``u3`` term or the site prior, and the dz family entered the pool because it had been
flagged after looking at all eight mice.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import BURSTS_CSV, RESULTS_DIR
from .contracts import center_within_mouse, load_training_labels, recordings_for

N_PERM = 300
SEED = 20261129
TRAIN_B = [1, 2, 3, 4, 5, 6]  # analysis B selects on these and scores Mice 7 and 8
SYNC = ("dz7_hh_wb_corr", "dz8_wb_on_hh_slope")
KEYS = ("yy", "ly", "ll", "xy", "lx", "xx")


# ----------------------------------------------------------------------------- data
@dataclass
class Frame:
    """Targets with y, log dose and K candidates, each centred on its mouse's mean."""

    mice: list[int]
    idx: dict[int, np.ndarray]
    ld: np.ndarray  # (N,)
    y: np.ndarray  # (N,)
    X: np.ndarray  # (N, K)
    names: list[str]

    @classmethod
    def build(cls, mouse, y, ld, X, names) -> Frame:
        mouse = np.asarray(mouse)
        mice = [int(m) for m in np.unique(mouse)]
        return cls(
            mice=mice,
            idx={m: np.flatnonzero(mouse == m) for m in mice},
            ld=center_within_mouse(np.asarray(ld, float), mouse),
            y=center_within_mouse(np.asarray(y, float), mouse),
            X=center_within_mouse(np.asarray(X, float), mouse),
            names=list(names),
        )

    def n_points(self, ms) -> int:
        return sum(len(self.idx[m]) for m in ms)


def load_table() -> tuple[pd.DataFrame, list[str], list[str]]:
    """One row per sonicated target: y, ld, the OLD level/shape features and the dz features."""
    lab = load_training_labels()  # every sonicated target in the labels file (Mice 1-8)
    bursts = pd.read_csv(BURSTS_CSV)
    bursts["mouse"] = bursts["mouse"].astype(int)
    rows = []
    for r in lab.itertuples():
        b = pd.concat([bursts[(bursts.mouse == r.mouse) & (bursts.recording == x)] for x in recordings_for(int(r.mouse), int(r.target))])
        f = {"mouse": int(r.mouse), "target": int(r.target), "y": r.y_logit, "ld": r.log_dose}
        for band in ("bb", "sub", "ultra", "wb"):
            x = b[band].values
            for th in (1.1, 1.2, 1.5):
                f[f"frac_{band}>{th}"] = np.mean(x > th)
            f[f"logsumex_{band}"] = np.log1p(np.sum(np.clip(x - 1, 0, None)))
            f[f"logmax_{band}"] = np.log(x.max())
            f[f"logmean_{band}"] = np.log(x.mean())
        h = b.h2.values
        f["log_h2_first30"] = np.log(h[:30].sum() / 1e4 + 1e-6)
        f["log_h2_last30"] = np.log(h[-30:].sum() / 1e4 + 1e-6)
        f["log_h2_max"] = np.log(h.max())
        f["log_h2_cv"] = np.log(h.std() / h.mean())
        f["log_h2_top10"] = np.log(np.sort(h)[-10:].sum() / 1e4)
        f["h2_wf_ratio"] = np.log(b.h2_wf.mean())
        f["logvolt"] = np.log(b.volt.mean() + 1e-6)
        f["logvoltmax"] = np.log(b.volt.max() + 1e-6)
        f["lognb"] = np.log(len(h))
        f["log_f0"] = np.log(b.f0.mean())
        rows.append(f)
    feats = pd.read_csv(RESULTS_DIR / "all_mice_trajectory_features.csv")
    dz = [c for c in feats.columns if c.startswith("dz")]
    d = pd.DataFrame(rows).merge(feats[["mouse", "target"] + dz], on=["mouse", "target"], how="left")
    if d[dz].isna().any().any():
        raise ValueError("a sonicated target has no dz features: rebuild with `python -m final_model.features`")
    old = [c for c in d.columns if c not in ("mouse", "target", "y", "ld") and c not in dz]
    return d, old, dz


# ----------------------------------------------------------------------------- vectorised least squares
def suff(fr: Frame, y: np.ndarray) -> dict[int, dict]:
    """Per-mouse sufficient statistics of 'y ~ ld + c' for every candidate c at once."""
    S = {}
    for m in fr.mice:
        i = fr.idx[m]
        l, yy, X = fr.ld[i], y[i], fr.X[i]
        S[m] = dict(yy=yy @ yy, ly=l @ yy, ll=l @ l, xy=X.T @ yy, lx=X.T @ l, xx=(X * X).sum(0))
    return S


def add(S, ms) -> dict:
    return {k: sum(S[m][k] for m in ms) for k in KEYS}


def minus(T, Sm) -> dict:
    return {k: T[k] - Sm[k] for k in T}


def solve(T):
    """(slope on ld, slope on c) per candidate; NaN where c is collinear with ld."""
    prod = T["ll"] * T["xx"]
    det = np.where(prod - T["lx"] ** 2 > 1e-9 * prod, prod - T["lx"] ** 2, np.nan)
    return (T["xx"] * T["ly"] - T["lx"] * T["xy"]) / det, (T["ll"] * T["xy"] - T["lx"] * T["ly"]) / det


def sse2(Sm, b1, b2):
    return Sm["yy"] - 2 * (b1 * Sm["ly"] + b2 * Sm["xy"]) + b1**2 * Sm["ll"] + 2 * b1 * b2 * Sm["lx"] + b2**2 * Sm["xx"]


def sse1(Sm, b):
    return Sm["yy"] - 2 * b * Sm["ly"] + b**2 * Sm["ll"]


def inner(fr: Frame, S, ms):
    """Leave-one-mouse-out RMSE of 'dose + c' for every candidate, and of dose only, over the mice ``ms``."""
    tot, sse, sse0 = add(S, ms), 0.0, 0.0
    for m in ms:
        rest = minus(tot, S[m])
        b1, b2 = solve(rest)
        sse = sse + sse2(S[m], b1, b2)
        sse0 += sse1(S[m], rest["ly"] / rest["ll"])
    n = fr.n_points(ms)
    return np.sqrt(sse / n), float(np.sqrt(sse0 / n))


def nested(fr: Frame, S, ms):
    """(RMSE dose only, RMSE dose + inner-selected, picks) with each mouse of ``ms`` held out in turn."""
    base = sel = 0.0
    picks = []
    for m0 in ms:
        tr = [m for m in ms if m != m0]
        r, _ = inner(fr, S, tr)
        c = int(np.nanargmin(r))
        picks.append(c)
        tot = add(S, tr)
        b1, b2 = solve(tot)
        sel += sse2(S[m0], b1, b2)[c]
        base += sse1(S[m0], tot["ly"] / tot["ll"])
    n = fr.n_points(ms)
    return float(np.sqrt(base / n)), float(np.sqrt(sel / n)), picks


def null_gains(fr: Frame, ms, n_perm: int = N_PERM, seed: int = SEED) -> np.ndarray:
    """Gains of the whole procedure when the within-mouse residuals of y after dose are permuted."""
    tot = add(suff(fr, fr.y), ms)
    b = tot["ly"] / tot["ll"]
    resid = fr.y - b * fr.ld
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_perm):
        rp = resid.copy()
        for m in ms:
            rp[fr.idx[m]] = rng.permutation(resid[fr.idx[m]])
        bs, ss, _ = nested(fr, suff(fr, b * fr.ld + rp), ms)
        out.append(bs - ss)
    return np.array(out)


def reading(gain: float, p: float) -> str:
    """The rule written before the first run."""
    if gain > 0 and p <= 0.05:
        return "survives selection"
    if gain <= 0 or p > 0.10:
        return "does not survive"
    return "inconclusive"


# ----------------------------------------------------------------------------- the two analyses
def pool_frame(d: pd.DataFrame, names: list[str]) -> Frame:
    return Frame.build(d["mouse"], d["y"], d["ld"], d[names].to_numpy(), names)


def analysis_a(d: pd.DataFrame, label: str, names: list[str], n_perm: int = N_PERM) -> dict:
    fr = pool_frame(d, names)
    S = suff(fr, fr.y)
    base, sel, picks = nested(fr, S, fr.mice)
    app, app0 = inner(fr, S, fr.mice)
    best = int(np.nanargmin(app))
    nulls = null_gains(fr, fr.mice, n_perm)
    gain = base - sel
    p = (np.sum(nulls >= gain) + 1) / (n_perm + 1)
    return dict(
        pool=label, n_candidates=len(names), rmse_dose_only=base, rmse_selected=sel, gain=gain,
        null_mean=nulls.mean(), null_sd=nulls.std(), p_perm=p, reading=reading(gain, p),
        apparent_dose_only=app0, apparent_best=names[best], apparent_best_rmse=float(app[best]),
        picks=";".join(f"{m}:{names[c]}" for m, c in zip(fr.mice, picks)),
    )


def analysis_b(d: pd.DataFrame, label: str, names: list[str]) -> list[dict]:
    fr = pool_frame(d, names)
    S = suff(fr, fr.y)
    r, r0 = inner(fr, S, TRAIN_B)
    order = np.argsort(np.where(np.isnan(r), np.inf, r))
    c = int(order[0])
    tot = add(S, TRAIN_B)
    b1, b2 = solve(tot)
    b = tot["ly"] / tot["ll"]
    rank = {n: int(np.where(order == names.index(n))[0][0]) + 1 for n in SYNC if n in names}
    scored = {m: (float(np.sqrt(sse1(S[m], b) / len(fr.idx[m]))), float(np.sqrt(sse2(S[m], b1, b2)[c] / len(fr.idx[m])))) for m in fr.mice if m not in TRAIN_B}
    replicates = names[c] in SYNC and all(sel < base for base, sel in scored.values())
    return [
        dict(pool=label, chosen=names[c], inner_rmse_chosen=float(r[c]), inner_rmse_dose_only=r0,
             rank_dz7=rank.get(SYNC[0]), rank_dz8=rank.get(SYNC[1]), mouse=m,
             rmse_dose_only=base, rmse_chosen=sel, replicates=replicates)
        for m, (base, sel) in scored.items()
    ]


def code_check(d: pd.DataFrame, old: list[str]):
    """OLD pool on Mice 1-6 only: must give the 11/18 screen's 0.927 / 1.000 on the 11/29 labels."""
    six = d[d.mouse.isin(TRAIN_B)]
    names = [c for c in old if six[c].std() > 1e-9]
    fr = pool_frame(six, names)
    base, sel, picks = nested(fr, suff(fr, fr.y), fr.mice)
    return base, sel, [names[c] for c in picks], len(names)


def main() -> None:
    d, old_all, dz = load_table()
    old = [c for c in old_all if d[c].std() > 1e-9]
    base, sel, picks, k = code_check(d, old_all)
    ok = (round(base, 3), round(sel, 3)) == (0.927, 1.0)
    print(f"code check, OLD pool on Mice 1-6 ({k} candidates): dose only {base:.3f}, selected {sel:.3f}, picks {picks}")
    print("  " + ("reproduces the 11/18 screen (0.927 / 1.000)" if ok else "DIFFERS from the 11/18 re-run (0.927 / 1.000): the labels or cache have changed"))

    pools = (("ALL (33 + dz1-8)", old + dz), ("DZ (final_model's 8)", dz), ("OLD (the 33)", old))
    rows_a = []
    print("\n=========== A: nested leave-one-mouse-out over Mice 1-8 ===========")
    for label, names in pools:
        a = analysis_a(d, label, names)
        rows_a.append(a)
        print(f"\n[{label}] {a['n_candidates']} candidates")
        print(f"  outer within-mouse RMSE: dose only {a['rmse_dose_only']:.3f}; dose + inner-selected {a['rmse_selected']:.3f}; gain {a['gain']:+.3f}")
        print(f"  null gain mean {a['null_mean']:+.3f} (sd {a['null_sd']:.3f}); permutation p = {a['p_perm']:.3f} -> {a['reading']}")
        print(f"  picks by held-out mouse: {a['picks']}")
        print(f"  apparent (selection and score on the same data): dose only {a['apparent_dose_only']:.3f}; best single {a['apparent_best']} {a['apparent_best_rmse']:.3f}")

    rows_b = []
    print("\n=========== B: select on Mice 1-6, score Mice 7 and 8 ===========")
    for label, names in (("ALL", old + dz), ("DZ", dz), ("OLD", old)):
        b = analysis_b(d, label, names)
        rows_b += b
        print(f"[{label}] chosen on Mice 1-6: {b[0]['chosen']} (inner RMSE {b[0]['inner_rmse_chosen']:.3f} vs dose only {b[0]['inner_rmse_dose_only']:.3f}); "
              f"rank of dz7/dz8: {b[0]['rank_dz7']}/{b[0]['rank_dz8']}; replicates: {b[0]['replicates']}")
        print("   held-out within-mouse RMSE, dose only -> dose + chosen: " + ", ".join(f"Mouse {r['mouse']} {r['rmse_dose_only']:.3f} -> {r['rmse_chosen']:.3f}" for r in b))

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows_a).round(4).to_csv(RESULTS_DIR / "nested_check_A.csv", index=False)
    out_b = pd.DataFrame(rows_b).round(4)
    out_b[["rank_dz7", "rank_dz8"]] = out_b[["rank_dz7", "rank_dz8"]].astype("Int64")  # blank where the pool has no dz
    out_b.to_csv(RESULTS_DIR / "nested_check_B.csv", index=False)
    print(f"\nwrote {RESULTS_DIR / 'nested_check_A.csv'} and nested_check_B.csv")


if __name__ == "__main__":
    main()
