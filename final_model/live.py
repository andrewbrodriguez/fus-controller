"""Live BubbleBeat: the causal refit the NewScopeTool readout runs during a session.

    .venv/bin/python -m final_model.live        # ~3 min; writes final_model/results/live_bubblebeat_*

**Exploratory, post hoc, not pre-registered**, like everything in ``final_model/``: BubbleBeat was chosen with all
eight mice visible, and this refit uses all eight. Its only test is leave-one-animal-out (LOAO) over Mice 1-8.

BubbleBeat as fitted (``evaluate.py``, ``M8_comod_animal_ridge``) centres its sync features on the whole session and
takes the mouse's level ``u3`` from every recording, so it exists only after the session. Here every feature uses only
the targets fired so far (firing order from ``results/acoustic_eda/recordings.csv``), which a readout can compute at
each target:

    eta = beta0 + beta1 * log(dose) + gamma * (u3c - u_mean) + theta7 * dz7c + theta8 * dz8c

    u3c       (mean hh_rel over the mouse's recordings fired so far, this one included - mu_u) / sd_u
    dz7c, dz8c  standardised z7 / z8 minus their mean over the mouse's targets fired so far, this one included
              (so 0 for the first target)

The structure and fitting rules are BubbleBeat's (``evaluate.fit_ladder_model``): a linear log-dose curve with mouse
offsets, a ridge of the offsets on u3c (alpha by leave-one-mouse-out, one row per target since u3c now varies within
a mouse), a ridge of the dose-adjusted within-mouse residuals on the two sync terms (alpha by leave-one-mouse-out),
and the Beta-Binomial predictive of ``trajectory_learner``. Folds and seeds are ``evaluate.run_ablation_ladder``'s, so
B0 and BubbleBeat as fitted are recomputed here under the same protocol and agree with ``ablation_scores.csv``.

The streaming features are ``fus.bubble`` (Python) and ``matlab/bubble_update.m``; ``tests/test_bubble.py`` checks
they reproduce the training features at the end of each target.
"""

from __future__ import annotations

import json
import math
import sys
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from . import COMOD_COLS, EDA_RECORDINGS_CSV, RESULTS_DIR, U_TRACK_COL
from .contracts import center_within_mouse
from .dose_and_animal import fit_dose_curve
from .trajectory_learner import BetaBinomialPredictive

MIN_SYNC_BURSTS = 45     # running sync tracks the end-of-target value (Spearman 0.81, 96% within 0.2 at 45 bursts)
MIN_LEVEL_BURSTS = 10    # bursts after the crossing before a target's own hh_rel joins u3 (Mice 1-8 minimum: 41)
ALPHA_LEVEL = (1.0, 2.0, 4.0, 8.0, 16.0)
ALPHA_SYNC = (2.0, 5.0, 10.0, 20.0, 40.0, 80.0)
SEED_FULL = 20261210
RANGE_MARGIN = 0.25       # feature range the readout accepts: training min/max widened by this share of the span
OUT_SCORES = RESULTS_DIR / "live_bubblebeat_scores.csv"
OUT_TARGETS = RESULTS_DIR / "live_bubblebeat_targets.csv"
OUT_PARAMS = RESULTS_DIR / "live_bubblebeat_params.json"
Y = "y_logit_clip"
CC = ("z7_cc", "z8_cc")


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------


def load(save_features_csv: bool = False) -> tuple[pd.DataFrame, dict]:
    """The 47 labelled targets of Mice 1-8 with the causal features added, and the label-free norm stats."""
    from .evaluate import load_evaluation_dataset
    from .features import recordings_for

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        df_train, _df_all, _seq, norm_stats = load_evaluation_dataset(save_features_csv=save_features_csv)
    rec = pd.read_csv(EDA_RECORDINGS_CSV)
    order_of = {(int(r.mouse), str(r.recording)): int(r.order) for r in rec.itertuples()}
    hh_rel_of = {(int(r.mouse), str(r.recording)): float(r.hh_rel) for r in rec.itertuples()}
    df = df_train.copy().reset_index(drop=True)
    df["ord"] = [max(order_of[(int(m), r)] for r in recordings_for(int(m), int(t))) for m, t in zip(df.mouse, df.target)]
    mu_u, sd_u = norm_stats["mu_u"][U_TRACK_COL], norm_stats["sd_u"][U_TRACK_COL]

    def u3(m: int, o: int) -> float:
        v = [x for (mm, name), x in hh_rel_of.items() if mm == m and order_of[(mm, name)] <= o]
        return (float(np.mean(v)) - mu_u) / sd_u

    df["u3_causal"] = [u3(int(m), int(o)) for m, o in zip(df.mouse, df.ord)]
    for c, cc in zip(COMOD_COLS, CC):
        out = np.zeros(len(df))
        for m in df.mouse.unique():
            sub = df[df.mouse == m].sort_values("ord")
            out[sub.index.to_numpy()] = (sub[c] - sub[c].expanding().mean()).to_numpy()
        df[cc] = out
    return df, norm_stats


# ---------------------------------------------------------------------------
# Fit
# ---------------------------------------------------------------------------


def _ridge(X: np.ndarray, r: np.ndarray, a: float) -> np.ndarray:
    return np.linalg.solve(X.T @ X + a * np.eye(X.shape[1]), X.T @ r)


@dataclass
class Fit:
    mode: str
    beta0: float
    beta1: float
    gamma: float
    u_mean: float
    theta: np.ndarray
    alpha_level: float
    alpha_sync: float
    sigma_a_resid: float
    bb: BetaBinomialPredictive
    u_col: str
    sync_cols: tuple

    def eta(self, d: pd.DataFrame) -> np.ndarray:
        e = self.beta0 + self.beta1 * d["log_dose"].to_numpy(float)
        if self.mode != "b0":
            e = e + self.gamma * (d[self.u_col].to_numpy(float) - self.u_mean) + self._sync(d) @ self.theta
        return e

    def _sync(self, d: pd.DataFrame) -> np.ndarray:
        if self.mode == "asfit":
            return center_within_mouse(d[list(COMOD_COLS)].to_numpy(float), d["mouse"].to_numpy(int))
        return d[list(self.sync_cols)].to_numpy(float)


def fit(d: pd.DataFrame, mode: str = "live", seed: int = 0) -> Fit:
    """``mode``: ``live`` (causal features), ``asfit`` (BubbleBeat as in evaluate.py) or ``b0`` (dose only)."""
    y = d[Y].to_numpy(float)
    ell = d["log_dose"].to_numpy(float)
    mice = d["mouse"].to_numpy(int)
    dc = fit_dose_curve(ell, y, mice, saturate=False)
    assert dc.tau == 0.0
    a_obs = np.array([dc.mouse_offsets[int(m)] for m in mice], float)
    gamma, u_mean, aa, theta, ac = 0.0, 0.0, math.nan, np.zeros(2), math.nan
    sigma = float(dc.sigma_a)
    u_col = "u3_causal" if mode == "live" else U_TRACK_COL
    if mode != "b0":
        if mode == "asfit":   # one row per mouse
            t = d[["mouse", U_TRACK_COL]].drop_duplicates("mouse").sort_values("mouse")
            u_rows, rows_m = t[U_TRACK_COL].to_numpy(float), t["mouse"].to_numpy(int)
            a_rows = np.array([dc.mouse_offsets[int(m)] for m in rows_m], float)
        else:                 # one row per target: u3c changes within a mouse
            u_rows, rows_m, a_rows = d[u_col].to_numpy(float), mice, a_obs
        best = (math.inf, 4.0)
        for a in ALPHA_LEVEL:
            errs = []
            for m in np.unique(rows_m):
                k = rows_m == m
                um = float(np.mean(u_rows[~k]))
                uc = u_rows[~k] - um
                g = float(np.dot(uc, a_rows[~k]) / (np.dot(uc, uc) + a))
                errs.extend(((a_rows[k] - (u_rows[k] - um) * g) ** 2).tolist())
            mse = float(np.mean(errs))
            if mse < best[0]:
                best = (mse, a)
        mse, aa = best
        u_mean = float(np.mean(u_rows))
        uc = u_rows - u_mean
        gamma = float(np.dot(uc, a_rows) / (np.dot(uc, uc) + aa))
        sigma = float(np.sqrt(max(mse, 0.25 ** 2)))
        r = dc.within_mouse_residuals(ell, y, mice)
        X = center_within_mouse(d[list(COMOD_COLS)].to_numpy(float), mice) if mode == "asfit" \
            else d[list(CC)].to_numpy(float)
        best = (math.inf, 15.0)
        for a in ALPHA_SYNC:
            se = 0.0
            for m in np.unique(mice):
                v = mice == m
                se += float(np.sum((r[v] - X[v] @ _ridge(X[~v], r[~v], a)) ** 2))
            if se < best[0]:
                best = (se, a)
        ac = best[1]
        theta = _ridge(X, r, ac)
        eta_fit = dc.beta0 + a_obs + dc.beta1 * ell + X @ theta
    else:
        eta_fit = dc.beta0 + a_obs + dc.beta1 * ell
    bb = BetaBinomialPredictive(sigma_a_resid=sigma, n_posterior_draws=1000, n_animal_draws=200, seed=seed).fit(
        d["k"].to_numpy(np.int64), d["n"].to_numpy(np.int64), eta_fit)
    return Fit(mode, float(dc.beta0), float(dc.beta1), gamma, u_mean, np.asarray(theta, float), aa, ac, sigma, bb,
               u_col, CC)


# ---------------------------------------------------------------------------
# Leave one animal out (evaluate.run_ablation_ladder's folds and seeds)
# ---------------------------------------------------------------------------


def loao(d: pd.DataFrame, mode: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    folds, tgt = [], []
    for held in sorted(d.mouse.unique()):
        v = d.mouse == held
        tr, va = d[~v].reset_index(drop=True), d[v].reset_index(drop=True)
        seed = 1000 + int(held) * 17
        f = fit(tr, mode, seed=seed)
        eta = f.eta(va)
        sc = f.bb.score_mouse(k_test=va["k"].to_numpy(np.int64), n_test=va["n"].to_numpy(np.int64),
                              eta_test_mean=eta, seed=seed + 1)
        y, frac = va[Y].to_numpy(float), va["frac"].to_numpy(float)
        folds.append(dict(mouse=int(held), n=len(va), sse=float(np.sum((y - eta) ** 2)),
                          wsse=float(np.sum(((y - y.mean()) - (eta - eta.mean())) ** 2)), elpd=float(sc["joint_elpd"]),
                          rho=float(spearmanr(eta, y).statistic) if np.std(eta) > 1e-12 else math.nan))
        for i in range(len(va)):
            tgt.append(dict(mode=mode, mouse=int(held), target=int(va.target[i]), ord=int(va.ord[i]), dose=float(va.dose[i]),
                            y=float(y[i]), eta=float(eta[i]), frac=float(frac[i]), pred_median=float(sc["pred_median"][i]),
                            q05=float(sc["q05"][i]), q25=float(sc["q25"][i]), q75=float(sc["q75"][i]),
                            q95=float(sc["q95"][i])))
    return pd.DataFrame(folds), pd.DataFrame(tgt)


LABELS = {"b0": "B0_linear_dose", "asfit": "BubbleBeat_as_fitted", "live": "BubbleBeat_live"}


def score_table(res: dict[str, tuple[pd.DataFrame, pd.DataFrame]], null_rmse: float) -> pd.DataFrame:
    b0 = res["b0"][0].set_index("mouse")
    rows = []
    for mode, (f, t) in res.items():
        n = int(f["n"].sum())
        sse = float(f["sse"].sum())
        dE = f.set_index("mouse")["elpd"] - b0["elpd"]
        err = 100.0 * (t["pred_median"] - t["frac"])
        rows.append(dict(
            model=LABELS[mode], n_targets=n, rmse=math.sqrt(sse / n), r2=1.0 - sse / (null_rmse ** 2 * n),
            within_rmse=math.sqrt(float(f["wsse"].sum()) / n), mean_rho=float(np.nanmean(f["rho"])),
            elpd=float(f["elpd"].sum()), d_elpd_vs_b0=float(dE.sum()),
            se_d_elpd=float(math.sqrt(len(dE)) * dE.std(ddof=1)) if mode != "b0" else 0.0,
            mice_better_rmse_than_b0=int((f.set_index("mouse")["sse"] < b0["sse"] - 1e-12).sum()),
            rmse_points=float(np.sqrt(np.mean(err ** 2))),
            median_width90_points=float(100.0 * np.median(t["q95"] - t["q05"])),
            inside_90=int(((t["frac"] >= t["q05"]) & (t["frac"] <= t["q95"])).sum()),
            inside_50=int(((t["frac"] >= t["q25"]) & (t["frac"] <= t["q75"])).sum())))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# The frozen model the readout uses
# ---------------------------------------------------------------------------


def frozen(d: pd.DataFrame | None = None, norm_stats: dict | None = None) -> dict:
    """The full-data live fit on the 47 targets, as the readout needs it (plus the dispersion draws, for the table)."""
    if d is None or norm_stats is None:
        d, norm_stats = load()
    f = fit(d, "live", seed=SEED_FULL)
    disp = f.bb.disp_fit_
    assert disp is not None

    def rng_(x: np.ndarray) -> list[float]:
        lo, hi = float(np.min(x)), float(np.max(x))
        pad = RANGE_MARGIN * (hi - lo)
        return [lo - pad, hi + pad]

    mz, sz = norm_stats["mu_z"], norm_stats["sd_z"]
    eta_fit = f.eta(d)
    return dict(
        coefficients=dict(beta0=f.beta0, beta1=f.beta1, gamma=f.gamma, u_mean=f.u_mean, theta=[float(v) for v in f.theta]),
        features=dict(
            mu_u=float(norm_stats["mu_u"][U_TRACK_COL]), sd_u=float(norm_stats["sd_u"][U_TRACK_COL]),
            mu_z7=float(mz[COMOD_COLS[0]]), sd_z7=float(sz[COMOD_COLS[0]]),
            mu_z8=float(mz[COMOD_COLS[1]]), sd_z8=float(sz[COMOD_COLS[1]]),
            min_sync_bursts=MIN_SYNC_BURSTS, min_level_bursts=MIN_LEVEL_BURSTS, eps=1e-12,
            range=dict(u3c=rng_(d["u3_causal"].to_numpy()), dz7=rng_(d[CC[0]].to_numpy()), dz8=rng_(d[CC[1]].to_numpy())),
            range_note=f"training min/max over the {len(d)} targets, widened by {RANGE_MARGIN:.0%} of the span each side",
            requires=dict(receiver_hz=1.7e6, receiver_rel_tol=0.05, freq_ratios=[2.0, 2.0], usebl=0)),
        fit=dict(alpha_level=f.alpha_level, alpha_sync=f.alpha_sync, sigma_a_resid=f.sigma_a_resid,
                 phi=float(disp["phi"]), log_phi=float(disp["log_phi"]), sd_log_phi=float(disp["sd_log_phi"]),
                 sd_delta0=float(disp["sd_delta0"]), seed=SEED_FULL, n_targets=int(len(d)),
                 mice=[int(m) for m in sorted(d.mouse.unique())],
                 dose_range=[float(d["dose"].min()), float(d["dose"].max())],
                 eta_fit_range=[float(eta_fit.min()), float(eta_fit.max())]),
        _draws=dict(log_phi=np.asarray(disp["log_phi_draws"], float), delta0=np.asarray(disp["delta0_draws"], float),
                    sigma_a=np.asarray(disp["sigma_a_draws"], float)),
    )


def predictive_fractions(draws: dict, eta: float, n_nominal: int, replicates: int,
                         rng: np.random.Generator) -> np.ndarray:
    """GFP+ fraction samples for a new mouse at linear predictor ``eta``: ``score_heldout_mouse``'s draws (posterior
    dispersion, intercept jitter and a fresh mouse offset per draw), ``replicates`` per posterior draw."""
    s = draws["log_phi"].size
    a = rng.standard_normal((s, replicates)) * draws["sigma_a"][:, None]
    p = np.clip(1.0 / (1.0 + np.exp(-(eta + draws["delta0"][:, None] + a))), 1e-6, 1 - 1e-6)
    phi = np.exp(np.clip(draws["log_phi"], -5.0, 12.0))[:, None]
    pb = rng.beta(np.maximum(p * phi, 1e-6), np.maximum((1.0 - p) * phi, 1e-6))
    return rng.binomial(n_nominal, np.clip(pb, 0.0, 1.0)) / n_nominal


def main() -> int:
    d, norm_stats = load()
    null_rmse = float(pd.read_csv(RESULTS_DIR / "ablation_scores.csv").set_index("model").loc["Null_no_acoustics", "rmse"])
    res = {m: loao(d, m) for m in ("b0", "asfit", "live")}
    S = score_table(res, null_rmse)
    ab = pd.read_csv(RESULTS_DIR / "ablation_scores.csv").set_index("model")
    for ours, theirs in (("B0_linear_dose", "B0_linear_dose"), ("BubbleBeat_as_fitted", "BubbleBeat")):
        got = S.set_index("model").loc[ours, "rmse"]
        if abs(got - ab.loc[theirs, "rmse"]) > 1e-9:
            print(f"WARNING: {ours} rmse {got:.6f} != ablation_scores.csv {ab.loc[theirs, 'rmse']:.6f}", file=sys.stderr)
            return 1
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    S.to_csv(OUT_SCORES, index=False)
    T = pd.concat([res[m][1].assign(model=LABELS[m]) for m in res], ignore_index=True)
    T.drop(columns="mode").to_csv(OUT_TARGETS, index=False)
    fz = frozen(d, norm_stats)
    fz.pop("_draws")
    OUT_PARAMS.write_text(json.dumps(fz, indent=2) + "\n")
    pd.set_option("display.width", 220)
    print(S.round(3).to_string(index=False))
    print(f"wrote {OUT_SCORES.name}, {OUT_TARGETS.name}, {OUT_PARAMS.name} in {RESULTS_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
