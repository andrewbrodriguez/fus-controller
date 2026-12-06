"""Reproducible controller-confound audit and emission-vs-prescription comparison.

    .venv/bin/python -m final_model.controller_audit

Writes:
  final_model/results/controller_audit.csv
  final_model/results/emission_vs_prescription.csv
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, t as t_dist

from . import RESULTS_DIR
from .contracts import center_within_mouse, load_training_labels, recordings_for
from .features import build_feature_table


def _fisher_ci(r: float, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Approximate 95% confidence interval for Pearson r via Fisher z."""
    if not np.isfinite(r) or abs(r) >= 1.0 or n <= 3:
        return (np.nan, np.nan)
    z = np.arctanh(r)
    se = 1.0 / np.sqrt(n - 3)
    z_crit = float(t_dist.ppf(1.0 - alpha / 2.0, df=max(n - 2, 1)))
    return (float(np.tanh(z - z_crit * se)), float(np.tanh(z + z_crit * se)))


def _loao_within_rmse(y: np.ndarray, ld: np.ndarray, feat: np.ndarray | None, mice: np.ndarray) -> float:
    """8-fold LOAO within-mouse demeaned RMSE for y ~ ld (+ feat)."""
    errs: list[float] = []
    for m in np.unique(mice):
        tr, te = mice != m, mice == m
        ytc = center_within_mouse(y[tr], mice[tr])
        ltc = center_within_mouse(ld[tr], mice[tr])
        if feat is None:
            b = float(np.dot(ltc, ytc) / np.dot(ltc, ltc))
            pred = b * (ld[te] - ld[te].mean())
        else:
            ftc = center_within_mouse(feat[tr], mice[tr])
            coef = np.linalg.lstsq(np.column_stack([ltc, ftc]), ytc, rcond=None)[0]
            pred = coef[0] * (ld[te] - ld[te].mean()) + coef[1] * (feat[te] - feat[te].mean())
        errs.extend(((y[te] - y[te].mean()) - pred).tolist())
    return float(np.sqrt(np.mean(np.square(errs))))


def run_controller_audit() -> tuple[pd.DataFrame, pd.DataFrame]:
    lab = load_training_labels()
    feat, _ = build_feature_table(save_csv=False)
    df = lab.merge(feat.drop(columns=["dose", "log_dose"]), on=["mouse", "target"], how="left")

    bursts = pd.read_csv("data/processed/acoustic/bursts.csv")
    bursts["mouse"] = bursts["mouse"].astype(int)
    recs = pd.read_csv("results/acoustic_eda/recordings.csv")
    recs["mouse"] = recs["mouse"].astype(int)

    mice = df["mouse"].to_numpy(dtype=int)
    y_all = df["y_logit"].to_numpy(dtype=float)
    ld_all = df["log_dose"].to_numpy(dtype=float)
    y_c = center_within_mouse(y_all, mice)
    ld_c = center_within_mouse(ld_all, mice)
    beta1 = float(np.dot(ld_c, y_c) / np.dot(ld_c, ld_c))
    r_y = y_c - beta1 * ld_c

    rows = []
    for row in df.itertuples():
        m, t = int(row.mouse), int(row.target)
        rnames = recordings_for(m, t)
        b = pd.concat([bursts[(bursts.mouse == m) & (bursts.recording == rn)] for rn in rnames], ignore_index=True)
        rc = recs[(recs.mouse == m) & (recs.recording.isin(rnames))]

        act = b[(~b["baseline"]) & (b["volt"] > 0.005)].copy()
        hh, wb, v = act["hh"].to_numpy(float), act["wb"].to_numpy(float), act["volt"].to_numpy(float)

        def _corr(x: np.ndarray, y: np.ndarray) -> float:
            if len(x) < 4 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
                return np.nan
            return float(np.corrcoef(x, y)[0, 1])

        post_list, dhh_list, dwb_list = [], [], []
        for rn in rnames:
            br = bursts[(bursts.mouse == m) & (bursts.recording == rn)]
            br = br[(~br["baseline"]) & (br["volt"] > 0.005)].reset_index(drop=True)
            rb_info = recs[(recs.mouse == m) & (recs.recording == rn)]
            rb = int(rb_info["ramp_bursts"].iloc[0]) if len(rb_info) and np.isfinite(rb_info["ramp_bursts"].iloc[0]) else 10
            post_list.append(br.iloc[rb:])
            if len(br) >= 5:
                dhh_list.append(np.diff(br["hh"].to_numpy(float)))
                dwb_list.append(np.diff(br["wb"].to_numpy(float)))
        post = pd.concat(post_list, ignore_index=True)
        post_clean = post[post["wb"] < 0.1]

        def _part_v(x: np.ndarray, y: np.ndarray, vv: np.ndarray) -> float:
            if len(x) < 5 or np.std(vv) < 1e-12:
                return _corr(x, y)
            X = np.column_stack([np.ones(len(vv)), vv])
            rx = x - X @ np.linalg.lstsq(X, x, rcond=None)[0]
            ry = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
            return _corr(rx, ry)

        prog_bursts = float(rc["programmed"].sum())
        goal_mid = float((0.5 * (rc["goal_lo"] + rc["goal_hi"]) * rc["programmed"]).sum())
        rows.append({
            "mouse": m,
            "target": t,
            "interlock": float(rc["interlock"].any()),
            "c_post": _corr(post["hh"].to_numpy(float), post["wb"].to_numpy(float)),
            "c_clean": _corr(post_clean["hh"].to_numpy(float), post_clean["wb"].to_numpy(float)),
            "c_pv_post": _part_v(post["hh"].to_numpy(float), post["wb"].to_numpy(float), post["volt"].to_numpy(float)),
            "c_diff": _corr(np.concatenate(dhh_list), np.concatenate(dwb_list)),
            "cum_h2": float(rc["cum_h2"].sum()),
            "prog_x_goal": goal_mid,
            "cum_v2": float(np.sum(v ** 2)),
            "cum_v": float(np.sum(v)),
            "prog_bursts": prog_bursts,
        })

    res = pd.DataFrame(rows)
    dz7 = df["dz7_hh_wb_corr"].to_numpy(float)
    il = res["interlock"].to_numpy(float)
    il_c = center_within_mouse(il, mice)

    # Partial correlations: dz7 | interlock and reverse interlock | dz7
    dz7_given_il = dz7 - il_c * (np.dot(il_c, dz7) / np.dot(il_c, il_c))
    ry_given_il = r_y - il_c * (np.dot(il_c, r_y) / np.dot(il_c, il_c))
    il_given_dz7 = il_c - dz7 * (np.dot(dz7, il_c) / np.dot(dz7, dz7))
    ry_given_dz7 = r_y - dz7 * (np.dot(dz7, r_y) / np.dot(dz7, dz7))

    # Within-mouse permutation p for interlock (20,000 draws)
    rng = np.random.default_rng(20261206)
    obs_r_il = float(pearsonr(il_c, r_y)[0])
    n_perm = 20000
    exceed = 0
    for _ in range(n_perm):
        shuf = np.empty_like(il)
        for m in np.unique(mice):
            idx = np.flatnonzero(mice == m)
            shuf[idx] = rng.permutation(il[idx])
        sc = center_within_mouse(shuf, mice)
        if abs(float(np.dot(sc, r_y) / (np.linalg.norm(sc) * np.linalg.norm(r_y)))) >= abs(obs_r_il):
            exceed += 1
    p_perm_il = (exceed + 1) / (n_perm + 1)

    audit_specs = [
        ("Dose only (B0)", None, None, None, None),
        ("Binary interlock flag (9/47)", il_c, r_y, il, p_perm_il),
        ("dz7 (all active bursts)", dz7, r_y, df["z7_hh_wb_corr"].to_numpy(float), None),
        ("dz7 | interlock (partial)", dz7_given_il, ry_given_il, None, None),
        ("interlock | dz7 (reverse partial)", il_given_dz7, ry_given_dz7, None, None),
        ("Post-ramp only", center_within_mouse(res["c_post"].to_numpy(float), mice), r_y, res["c_post"].to_numpy(float), None),
        ("Post-ramp, WB < 0.1", center_within_mouse(res["c_clean"].to_numpy(float), mice), r_y, res["c_clean"].to_numpy(float), None),
        ("Post-ramp, partial on V_t", center_within_mouse(res["c_pv_post"].to_numpy(float), mice), r_y, res["c_pv_post"].to_numpy(float), None),
        ("First differences (dHH, dWB)", center_within_mouse(res["c_diff"].to_numpy(float), mice), r_y, res["c_diff"].to_numpy(float), None),
    ]

    audit_rows = []
    for label, x_vec, y_vec, loao_arr, p_perm in audit_specs:
        if x_vec is None:
            r_val = p_val = ci_lo = ci_hi = np.nan
            w_rmse = _loao_within_rmse(y_all, ld_all, None, mice)
        else:
            r_val, p_val = pearsonr(x_vec, y_vec)
            ci_lo, ci_hi = _fisher_ci(float(r_val), len(x_vec))
            w_rmse = _loao_within_rmse(y_all, ld_all, loao_arr, mice) if loao_arr is not None else np.nan
        audit_rows.append({
            "feature": label,
            "r": float(r_val) if np.isfinite(r_val) else np.nan,
            "ci95_lo": ci_lo,
            "ci95_hi": ci_hi,
            "p_parametric": float(p_val) if np.isfinite(p_val) else np.nan,
            "p_perm_within_mouse": p_perm if p_perm is not None else np.nan,
            "loao_within_rmse": w_rmse,
        })
    audit_df = pd.DataFrame(audit_rows)

    # Emission vs. prescription / transmitted drive comparison (A7)
    pred_rows = []
    for name, col in [
        ("Measured 2nd-harmonic dose (cum_h2)", "cum_h2"),
        ("Programmed bursts x goal", "prog_x_goal"),
        ("Cumulative drive V^2", "cum_v2"),
        ("Cumulative drive V", "cum_v"),
        ("Programmed bursts alone", "prog_bursts"),
    ]:
        lp = np.log(res[col].to_numpy(float))
        lp_c = center_within_mouse(lp, mice)
        r_v, _ = pearsonr(lp_c, y_c)
        ci_lo, ci_hi = _fisher_ci(float(r_v), len(y_c))
        # 8-fold LOAO within-mouse RMSE using log predictor alone
        w_rmse = _loao_within_rmse(y_all, lp, None, mice)
        pred_rows.append({
            "predictor": name,
            "within_mouse_r": float(r_v),
            "ci95_lo": ci_lo,
            "ci95_hi": ci_hi,
            "loao_within_rmse": w_rmse,
        })
    pred_df = pd.DataFrame(pred_rows)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    audit_df.to_csv(RESULTS_DIR / "controller_audit.csv", index=False)
    pred_df.to_csv(RESULTS_DIR / "emission_vs_prescription.csv", index=False)
    return audit_df, pred_df


if __name__ == "__main__":
    a_df, p_df = run_controller_audit()
    print("=== Controller Audit ===")
    print(a_df.round(3).to_string(index=False))
    print("\n=== Emission vs Prescription (N = 47) ===")
    print(p_df.round(3).to_string(index=False))
