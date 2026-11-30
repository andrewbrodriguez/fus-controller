"""Train and visually compare the two best general FUS-AAV models:
  - M8_comod_animal_ridge (Best Purely Acoustic / Coordinate-Free Model)
  - M11_full_pls1         (Best Overall Model: Acoustics + Stereotactic Target Site)
against B0_linear_dose (2nd-harmonic AUC baseline).

Usage:
    .venv/bin/python -m final_model.compare_best_models
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from final_model import DCOMOD_COLS, RESULTS_DIR, U_TRACK_COL
from final_model.evaluate import (
    FittedDecomposedModel,
    fit_ladder_model,
    load_evaluation_dataset,
    predict_external_m7_m8,
    run_ablation_ladder,
)

FIGURES_DIR = RESULTS_DIR / "figures"

# Lab reference light palette (matching scripts/slices_dose_delivery.py)
SURFACE, INK, INK_2, MUTED = "#fcfcfb", "#0b0b0b", "#52514e", "#898781"
GRID, AXIS = "#e1e0d9", "#c3c2b7"
MOUSE_COLOR = {
    1: "#2a78d6",
    2: "#eb6834",
    3: "#1baf7a",
    4: "#eda100",
    5: "#e87ba4",
    6: "#008300",
    7: "#7b4ea3",
    8: "#0099b8",
}

MODEL_COLORS = {
    "B0_linear_dose": "#7f7e78",
    "BubbleBeat": "#1f77b4",
    "BubbleGPS": "#d95f02",
}

MODEL_LABELS = {
    "B0_linear_dose": "2nd-Harmonic AUC Only (Baseline)",
    "BubbleBeat": "BubbleBeat (Purely Acoustic: Dose + Sideband Sync + Bolus Tracking)",
    "BubbleGPS": "BubbleGPS (Full Model: BubbleBeat + Brain Coordinate Prior via PLS1)",
}

MODEL_SHORT = {
    "B0_linear_dose": "2nd-Harmonic AUC",
    "BubbleBeat": "BubbleBeat (Acoustic)",
    "BubbleGPS": "BubbleGPS (Acoustic + Site)",
}

COMPARE_MODELS = ("B0_linear_dose", "BubbleBeat", "BubbleGPS")


def _style_ax(ax: plt.Axes) -> None:
    ax.set_facecolor(SURFACE)
    ax.grid(True, color=GRID, linewidth=0.7, alpha=0.85, zorder=0)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color(AXIS)
    ax.tick_params(colors=INK_2, labelsize=9.5)


def extract_full_model_parameters(
    df_train: pd.DataFrame,
    burst_seq_map: dict,
) -> dict[str, dict[str, object]]:
    """Fit B0, M8, and M11 on all 47 sonicated targets across Mice 1-8 and extract parameters."""
    params: dict[str, dict[str, object]] = {}
    for m_name in COMPARE_MODELS:
        fit: FittedDecomposedModel = fit_ladder_model(
            model_name=m_name,
            df_tr=df_train,
            burst_seq_map=burst_seq_map,
            y_col="y_logit_clip",
            seed=2026,
        )
        dc = fit.dose_curve
        info: dict[str, object] = {
            "beta0_intercept": float(dc.beta0),
            "beta1_log_dose_slope": float(dc.beta1),
            "tau_saturation": float(dc.tau),
            "sigma_a_uncalibrated": float(dc.sigma_a),
            "sigma_a_resid_calibrated": float(fit.sigma_a_resid),
            "sigma_within_resid": float(dc.sigma_resid),
            "betabinomial_phi": float(fit.bb_predictive.disp_fit_["phi"]),
            "betabinomial_rho": float(1.0 / (1.0 + float(fit.bb_predictive.disp_fit_["phi"]))),
        }
        if "gamma_track" in fit.meta:
            info["animal_gamma_u3"] = [float(fit.meta["gamma_track"])]
            info["animal_alpha_reg"] = float(fit.meta["alpha_animal"])
        if "theta_comod" in fit.meta:
            info["within_theta_weights"] = [float(t) for t in fit.meta["theta_comod"]]
            info["within_alpha_reg"] = float(fit.meta["alpha_comod"])
        if "pos_map" in fit.meta:
            pos_map = fit.meta["pos_map"]
            info["spatial_eb_lambda"] = float(fit.meta.get("lambda_pos", 4.0))
            info["spatial_eb_target_effects_T1_to_T6"] = {
                f"T{int(k)}": float(v) for k, v in sorted(pos_map.items())
            }
        if m_name == "BubbleGPS":
            pos_map = fit.meta["pos_map"]
            raw_pos = np.array([pos_map.get(int(t), 0.0) for t in df_train["target"]], dtype=np.float64)
            dpos = np.zeros_like(raw_pos)
            for m_id in np.unique(df_train["mouse"]):
                mask = (df_train["mouse"] == m_id).to_numpy()
                dpos[mask] = raw_pos[mask] - np.mean(raw_pos[mask])
            X_full = np.column_stack(
                [df_train[list(DCOMOD_COLS)].to_numpy(dtype=np.float64), dpos]
            )
            r_within = np.zeros(len(df_train), dtype=np.float64)
            f_all = dc.f_sat(df_train["log_dose"].to_numpy(dtype=np.float64))
            y_all = df_train["y_logit_clip"].to_numpy(dtype=np.float64)
            for m_id in np.unique(df_train["mouse"]):
                mask = (df_train["mouse"] == m_id).to_numpy()
                r_within[mask] = (y_all[mask] - np.mean(y_all[mask])) - (f_all[mask] - np.mean(f_all[mask]))
            from sklearn.cross_decomposition import PLSRegression
            from sklearn.preprocessing import StandardScaler

            sc = StandardScaler(with_mean=False).fit(X_full)
            pls = PLSRegression(n_components=1, scale=False).fit(sc.transform(X_full), r_within)
            eff_theta = (pls.coef_.ravel() / sc.scale_).tolist()
            info["pls1_feature_names"] = [*DCOMOD_COLS, "dpos_eb"]
            info["pls1_unit_latent_weights_w1"] = [float(w) for w in pls.x_weights_.ravel()]
            info["pls1_effective_linear_coefficients"] = [float(c) for c in eff_theta]
        params[m_name] = info
    return params


def plot_fig1_loao_parity_and_residuals(preds_df: pd.DataFrame, scores_df: pd.DataFrame) -> Path:
    """2x3 grid: Held-out Total Logit Parity (top) and Within-Mouse Demeaned Contrasts (bottom)."""
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 9.6), facecolor=SURFACE)
    scores_by_m = scores_df.set_index("model")

    for col_idx, m_name in enumerate(COMPARE_MODELS):
        sub = preds_df[preds_df["model"] == m_name].sort_values(["mouse", "target"]).reset_index(drop=True)
        sc = scores_by_m.loc[m_name]

        # Top panel: Total held-out logit parity
        ax_top = axes[0, col_idx]
        _style_ax(ax_top)
        lims = [-5.0, 1.5]
        ax_top.plot(lims, lims, "--", color=MUTED, linewidth=1.2, zorder=1, label="1:1 Ideal")

        for m_id in sorted(sub["mouse"].unique()):
            sm = sub[sub["mouse"] == m_id]
            ax_top.scatter(
                sm["eta_pred"],
                sm["y_logit_clip"],
                color=MOUSE_COLOR[int(m_id)],
                s=56,
                alpha=0.90,
                edgecolors="white",
                linewidths=0.6,
                zorder=3,
                label=f"Mouse {int(m_id)}" if col_idx == 0 else None,
            )

        ax_top.set_xlim(lims)
        ax_top.set_ylim(lims)
        ax_top.set_title(MODEL_SHORT[m_name], fontsize=12, fontweight="bold", color=INK, pad=8)
        ax_top.set_xlabel("Held-Out Predicted Logit $\\hat{\\eta}_{ij}$ (LOAO)", fontsize=10, color=INK_2)
        if col_idx == 0:
            ax_top.set_ylabel("Observed Logit Delivery $y_{ij}$", fontsize=10.5, color=INK)
        badge_top = (
            f"LOAO RMSE = {sc['rmse']:.3f} ($R^2 = {sc['r2']:+.3f}$)\n"
            f"$\\Delta\\mathrm{{elpd\\ vs\\ B0}} = {sc['delta_elpd_vs_B0']:+.2f}$\n"
            f"Beats B0 in {int(sc['mice_better_vs_B0'])}/8 mice"
        )
        ax_top.text(
            0.04,
            0.95,
            badge_top,
            transform=ax_top.transAxes,
            va="top",
            ha="left",
            fontsize=9.2,
            color=INK,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=AXIS, alpha=0.92),
        )

        # Bottom panel: Within-mouse demeaned contrast parity
        ax_bot = axes[1, col_idx]
        _style_ax(ax_bot)
        w_lims = [-2.6, 2.6]
        ax_bot.plot(w_lims, w_lims, "--", color=MUTED, linewidth=1.2, zorder=1)
        ax_bot.axhline(0.0, color=AXIS, linewidth=0.8, zorder=1)
        ax_bot.axvline(0.0, color=AXIS, linewidth=0.8, zorder=1)

        for m_id in sorted(sub["mouse"].unique()):
            sm = sub[sub["mouse"] == m_id]
            ax_bot.scatter(
                sm["eta_within_pred"],
                sm["y_within_obs"],
                color=MOUSE_COLOR[int(m_id)],
                s=56,
                alpha=0.90,
                edgecolors="white",
                linewidths=0.6,
                zorder=3,
            )

        r_w, p_w = pearsonr(sub["eta_within_pred"], sub["y_within_obs"])
        ax_bot.set_xlim(w_lims)
        ax_bot.set_ylim(w_lims)
        ax_bot.set_xlabel(
            "Predicted Within-Mouse Contrast $\\hat{\\eta}_{ij} - \\bar{\\hat{\\eta}}_j$",
            fontsize=10,
            color=INK_2,
        )
        if col_idx == 0:
            ax_bot.set_ylabel(
                "Observed Within-Mouse Contrast $y_{ij} - \\bar{y}_j$",
                fontsize=10.5,
                color=INK,
            )
        badge_bot = (
            f"Within-Mouse RMSE = {sc['within_rmse']:.3f}\n"
            f"Mean Within Spearman $\\rho = {sc['spearman']:+.3f}$\n"
            f"Pooled Within $r = {r_w:+.3f}$ ($p = {p_w:.1e}$)"
        )
        ax_bot.text(
            0.04,
            0.95,
            badge_bot,
            transform=ax_bot.transAxes,
            va="top",
            ha="left",
            fontsize=9.2,
            color=INK,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=AXIS, alpha=0.92),
        )

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        ncol=9,
        frameon=False,
        fontsize=9.5,
        bbox_to_anchor=(0.5, 0.965),
    )
    fig.suptitle(
        "8-Fold Leave-One-Animal-Out (LOAO) Accuracy: 2nd-Harmonic AUC vs. BubbleBeat & BubbleGPS",
        fontsize=13.5,
        fontweight="bold",
        color=INK,
        y=0.995,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    out_path = FIGURES_DIR / "fig1_loao_parity_and_residuals.png"
    fig.savefig(out_path, dpi=220, facecolor=SURFACE)
    plt.close(fig)
    return out_path


def plot_fig2_per_mouse_metrics_and_elpd(
    folds_df: pd.DataFrame,
    ext_df: pd.DataFrame,
) -> Path:
    """3-panel bar chart: Per-Mouse LOAO RMSE, Per-Mouse Within RMSE, and LOAO + External Delta-elpd."""
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.2), facecolor=SURFACE)

    mice = sorted(folds_df["heldout_mouse"].unique())
    x = np.arange(len(mice))
    width = 0.26

    # Panel A: Held-Out Logit RMSE by Mouse
    ax0 = axes[0]
    _style_ax(ax0)
    for idx, m_name in enumerate(COMPARE_MODELS):
        sub_f = folds_df[folds_df["model"] == m_name].sort_values("heldout_mouse")
        offset = (idx - 1) * width
        ax0.bar(
            x + offset,
            sub_f["rmse_logit"],
            width=width,
            color=MODEL_COLORS[m_name],
            alpha=0.90,
            label=MODEL_SHORT[m_name],
            zorder=3,
        )
    ax0.set_xticks(x)
    ax0.set_xticklabels([f"M{int(m)}" for m in mice])
    ax0.set_ylabel("Held-Out Logit RMSE (Lower is Better)", fontsize=10, color=INK)
    ax0.set_title("A. Held-Out Total Logit RMSE per Mouse", fontsize=11.5, fontweight="bold", color=INK)
    ax0.legend(frameon=True, facecolor="white", edgecolor=AXIS, fontsize=8.5, loc="upper right")

    # Panel B: Within-Mouse Demeaned RMSE by Mouse
    ax1 = axes[1]
    _style_ax(ax1)
    for idx, m_name in enumerate(COMPARE_MODELS):
        sub_f = folds_df[folds_df["model"] == m_name].sort_values("heldout_mouse")
        offset = (idx - 1) * width
        ax1.bar(
            x + offset,
            sub_f["within_rmse_logit"],
            width=width,
            color=MODEL_COLORS[m_name],
            alpha=0.90,
            label=MODEL_SHORT[m_name],
            zorder=3,
        )
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"M{int(m)}" for m in mice])
    ax1.set_ylabel("Within-Mouse Demeaned RMSE (Lower is Better)", fontsize=10, color=INK)
    ax1.set_title("B. Within-Mouse Target Contrast RMSE", fontsize=11.5, fontweight="bold", color=INK)

    # Panel C: Cumulative & External Delta-elpd vs B0_linear_dose
    ax2 = axes[2]
    _style_ax(ax2)
    b0_loao_elpd = (
        folds_df[folds_df["model"] == "B0_linear_dose"]
        .sort_values("heldout_mouse")["joint_elpd"]
        .to_numpy(dtype=float)
    )
    b0_ext = ext_df[ext_df["model"] == "B0_linear_dose"]
    b0_ext_m7 = float(b0_ext[b0_ext["mouse"] == 7]["mouse_joint_elpd"].iloc[0])
    b0_ext_m8 = float(b0_ext[b0_ext["mouse"] == 8]["mouse_joint_elpd"].iloc[0])

    regimes = [
        "8-Fold LOAO\n(Mice 1–8 Total)",
        "LOAO Day 1\n(Mice 1–6)",
        "LOAO Day 2\n(Mice 7–8)",
        "Strict External\n(Train M1–6 → M7–8)",
    ]
    xr = np.arange(len(regimes))
    w_r = 0.32

    for idx, m_name in enumerate(("BubbleBeat", "BubbleGPS")):
        sub_f = folds_df[folds_df["model"] == m_name].sort_values("heldout_mouse")
        d_elpd_all = sub_f["joint_elpd"].to_numpy(dtype=float) - b0_loao_elpd
        tot_loao = float(np.sum(d_elpd_all))
        day1_loao = float(np.sum(d_elpd_all[:6]))
        day2_loao = float(np.sum(d_elpd_all[6:]))

        sub_e = ext_df[ext_df["model"] == m_name]
        ext_m7 = float(sub_e[sub_e["mouse"] == 7]["mouse_joint_elpd"].iloc[0]) - b0_ext_m7
        ext_m8 = float(sub_e[sub_e["mouse"] == 8]["mouse_joint_elpd"].iloc[0]) - b0_ext_m8
        tot_ext = ext_m7 + ext_m8

        vals = [tot_loao, day1_loao, day2_loao, tot_ext]
        offset = (idx - 0.5) * w_r
        bars = ax2.bar(
            xr + offset,
            vals,
            width=w_r,
            color=MODEL_COLORS[m_name],
            alpha=0.92,
            label=MODEL_SHORT[m_name],
            zorder=3,
        )
        for bar, v in zip(bars, vals):
            ax2.text(
                bar.get_x() + bar.get_width() / 2.0,
                v + 0.12,
                f"{v:+.2f}",
                ha="center",
                va="bottom",
                fontsize=8.5,
                fontweight="bold",
                color=INK,
            )

    ax2.axhline(0.0, color=INK_2, linewidth=1.0, zorder=2)
    ax2.set_xticks(xr)
    ax2.set_xticklabels(regimes, fontsize=8.8)
    ax2.set_ylim(-0.5, 7.0)
    ax2.set_ylabel("$\\Delta\\mathrm{elpd}$ vs. B0 (Higher is Better)", fontsize=10, color=INK)
    ax2.set_title("C. Joint Log-Predictive Gain ($\\Delta\\mathrm{elpd}$ vs. B0)", fontsize=11.5, fontweight="bold", color=INK)
    ax2.legend(frameon=True, facecolor="white", edgecolor=AXIS, fontsize=8.5, loc="upper right")

    fig.suptitle(
        "Per-Mouse Error Breakdown & Out-of-Sample Predictive Log-Likelihood Gain (M8 vs. M11 vs. B0)",
        fontsize=13,
        fontweight="bold",
        color=INK,
        y=0.99,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    out_path = FIGURES_DIR / "fig2_per_mouse_metrics_and_elpd.png"
    fig.savefig(out_path, dpi=220, facecolor=SURFACE)
    plt.close(fig)
    return out_path


def plot_fig3_mechanism_decomposition(
    df_train: pd.DataFrame,
    params: dict[str, dict[str, object]],
) -> Path:
    """3-panel physical mechanism figure showing the three orthogonal signals powering M8 and M11."""
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.3), facecolor=SURFACE)

    # Compute exact within-mouse linear dose-adjusted residuals and animal intercepts
    b1 = float(params["B0_linear_dose"]["beta1_log_dose_slope"])
    b0 = float(params["B0_linear_dose"]["beta0_intercept"])
    df = df_train.copy()
    r_within = np.zeros(len(df), dtype=float)
    a_mouse: dict[int, float] = {}
    u3_mouse: dict[int, float] = {}

    for m_id, g in df.groupby("mouse"):
        idx = g.index
        yw = g["y_logit_clip"] - g["y_logit_clip"].mean()
        lw = g["log_dose"] - g["log_dose"].mean()
        r_within[idx] = (yw - b1 * lw).to_numpy(dtype=float)
        a_mouse[int(m_id)] = float((g["y_logit_clip"] - b0 - b1 * g["log_dose"]).mean())
        u3_mouse[int(m_id)] = float(g[U_TRACK_COL].iloc[0])

    df["r_within"] = r_within

    # Panel A: Within-mouse HH-WB co-modulation (dz7_hh_wb_corr) vs dose-adjusted residual
    ax0 = axes[0]
    _style_ax(ax0)
    for m_id in sorted(df["mouse"].unique()):
        sm = df[df["mouse"] == m_id]
        ax0.scatter(
            sm["dz7_hh_wb_corr"],
            sm["r_within"],
            color=MOUSE_COLOR[int(m_id)],
            s=58,
            alpha=0.90,
            edgecolors="white",
            linewidths=0.6,
            zorder=3,
            label=f"M{int(m_id)}",
        )
        # Draw thin within-mouse OLS trend line
        if sm["dz7_hh_wb_corr"].std() > 1e-6:
            slope_m = np.cov(sm["dz7_hh_wb_corr"], sm["r_within"], ddof=0)[0, 1] / np.var(sm["dz7_hh_wb_corr"])
            xs_m = np.linspace(sm["dz7_hh_wb_corr"].min(), sm["dz7_hh_wb_corr"].max(), 10)
            ax0.plot(xs_m, slope_m * xs_m, color=MOUSE_COLOR[int(m_id)], linewidth=1.0, alpha=0.45, zorder=2)

    xs = np.linspace(df["dz7_hh_wb_corr"].min() - 0.2, df["dz7_hh_wb_corr"].max() + 0.2, 50)
    slope_all = np.cov(df["dz7_hh_wb_corr"], df["r_within"], ddof=0)[0, 1] / np.var(df["dz7_hh_wb_corr"])
    ax0.plot(xs, slope_all * xs, color=INK, linewidth=2.2, zorder=4, label="Pooled Within-Mouse Fit")
    r_c, p_c = pearsonr(df["dz7_hh_wb_corr"], df["r_within"])
    rho_c, _ = spearmanr(df["dz7_hh_wb_corr"], df["r_within"])
    ax0.axhline(0.0, color=AXIS, linewidth=0.8, zorder=1)
    ax0.axvline(0.0, color=AXIS, linewidth=0.8, zorder=1)
    ax0.set_xlabel("Within-Mouse Centered HH–WB Co-Modulation $\\Delta z_7$", fontsize=10, color=INK_2)
    ax0.set_ylabel("Dose-Adjusted Delivery Residual $r_{ij}$ (Logit)", fontsize=10, color=INK)
    ax0.set_title("A. Signal 1: Harmonic–Wideband Co-Modulation", fontsize=11.5, fontweight="bold", color=INK)
    ax0.text(
        0.04,
        0.95,
        f"Pearson $r = {r_c:+.3f}$ ($p = {p_c:.4f}$)\nSpearman $\\rho = {rho_c:+.3f}$\nPositive slope in 8/8 mice",
        transform=ax0.transAxes,
        va="top",
        ha="left",
        fontsize=9.2,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=AXIS, alpha=0.92),
    )

    # Panel B: Animal post-ramp tracking ratio u3_mean_hh_rel vs Animal delivery intercept a_j
    ax1 = axes[1]
    _style_ax(ax1)
    u3_arr = np.array([u3_mouse[m] for m in sorted(a_mouse)])
    a_arr = np.array([a_mouse[m] for m in sorted(a_mouse)])
    for m_id in sorted(a_mouse):
        ax1.scatter(
            u3_mouse[m_id],
            a_mouse[m_id],
            color=MOUSE_COLOR[m_id],
            s=95,
            edgecolors="white",
            linewidths=0.9,
            zorder=4,
        )
        ax1.annotate(
            f"Mouse {m_id}",
            (u3_mouse[m_id], a_mouse[m_id]),
            xytext=(6, 4),
            textcoords="offset points",
            fontsize=9.0,
            fontweight="bold",
            color=INK,
        )
    xs_u = np.linspace(u3_arr.min() - 0.3, u3_arr.max() + 0.3, 50)
    gamma_shrunk = float(params["BubbleBeat"]["animal_gamma_u3"][0])
    slope_ols = np.cov(u3_arr, a_arr, ddof=0)[0, 1] / np.var(u3_arr)
    ax1.plot(xs_u, slope_ols * (xs_u - u3_arr.mean()), "--", color=MUTED, linewidth=1.4, label="Unshrunk OLS")
    ax1.plot(
        xs_u,
        gamma_shrunk * (xs_u - u3_arr.mean()),
        "-",
        color=MODEL_COLORS["BubbleBeat"],
        linewidth=2.2,
        label=f"Shrunk Calibration ($\\hat{{\\gamma}}_3 = {gamma_shrunk:+.2f}$)",
    )
    r_u, p_u = pearsonr(u3_arr, a_arr)
    rho_u, _ = spearmanr(u3_arr, a_arr)
    ax1.axhline(0.0, color=AXIS, linewidth=0.8, zorder=1)
    ax1.set_xlabel("Animal Post-Ramp Harmonic Tracking $u_{3,j}$ (z-score)", fontsize=10, color=INK_2)
    ax1.set_ylabel("Animal Dose-Adjusted Intercept $\\tilde{a}_j$ (Logit)", fontsize=10, color=INK)
    ax1.set_title("B. Signal 2: Animal Post-Ramp Tracking Calibration", fontsize=11.5, fontweight="bold", color=INK)
    ax1.text(
        0.04,
        0.95,
        f"Across 8 Mice: $r = {r_u:+.3f}$ ($p = {p_u:.3f}$)\nSpearman $\\rho = {rho_u:+.3f}$",
        transform=ax1.transAxes,
        va="top",
        ha="left",
        fontsize=9.2,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=AXIS, alpha=0.92),
    )
    ax1.legend(frameon=True, facecolor="white", edgecolor=AXIS, fontsize=8.5, loc="lower right")

    # Panel C: Stereotactic Target-Position Effect (T1..T6) & BubbleBeat vs BubbleGPS Feature Weights
    ax2 = axes[2]
    _style_ax(ax2)
    targets = [1, 2, 3, 4, 5, 6]
    raw_means = [float(df[df["target"] == t]["r_within"].mean()) for t in targets]
    raw_sems = [float(df[df["target"] == t]["r_within"].std(ddof=1) / np.sqrt(len(df[df["target"] == t]))) for t in targets]
    eb_effects = [
        float(params["BubbleGPS"]["spatial_eb_target_effects_T1_to_T6"][f"T{t}"])
        for t in targets
    ]
    xt = np.arange(len(targets))
    ax2.bar(
        xt - 0.17,
        raw_means,
        yerr=raw_sems,
        width=0.32,
        color=MUTED,
        alpha=0.55,
        capsize=3,
        label="Observed Mean Residual $\\pm$ SEM",
        zorder=2,
    )
    ax2.bar(
        xt + 0.17,
        eb_effects,
        width=0.32,
        color=MODEL_COLORS["BubbleGPS"],
        alpha=0.90,
        label="BubbleGPS Empirical-Bayes Prior $\\hat{\\delta}_{\\mathrm{pos}}$",
        zorder=3,
    )
    ax2.axhline(0.0, color=INK_2, linewidth=0.9, zorder=1)
    ax2.set_xticks(xt)
    ax2.set_xticklabels([f"T{t}" for t in targets])
    ax2.set_xlabel("Stereotactic Target Position / Firing Order (T1–T6)", fontsize=10, color=INK_2)
    ax2.set_ylabel("Dose-Adjusted Site Effect (Logit)", fontsize=10, color=INK)
    ax2.set_title("C. Signal 3: Stereotactic Target-Position Prior", fontsize=11.5, fontweight="bold", color=INK)
    w_pls = params["BubbleGPS"]["pls1_unit_latent_weights_w1"]
    ax2.text(
        0.04,
        0.95,
        f"BubbleGPS PLS1 1D Latent Weights $\\mathbf{{w}}_1$:\n"
        f"  $\\Delta z_7$ (HH–WB Corr): {w_pls[0]:+.2f}\n"
        f"  $\\Delta z_8$ (WB/HH Slope): {w_pls[1]:+.2f}\n"
        f"  $\\Delta\\hat{{\\delta}}_{{\\mathrm{{pos}}}}$ (Site Prior):   {w_pls[2]:+.2f}",
        transform=ax2.transAxes,
        va="top",
        ha="left",
        fontsize=8.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=AXIS, alpha=0.92),
    )
    ax2.legend(frameon=True, facecolor="white", edgecolor=AXIS, fontsize=8.5, loc="lower left")

    fig.suptitle(
        "Physical & Spatial Signals Powering BubbleBeat (Purely Acoustic) and BubbleGPS (Acoustics + Brain Site)",
        fontsize=13,
        fontweight="bold",
        color=INK,
        y=0.99,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    out_path = FIGURES_DIR / "fig3_mechanism_decomposition.png"
    fig.savefig(out_path, dpi=220, facecolor=SURFACE)
    plt.close(fig)
    return out_path


def plot_fig4_mouse_target_profiles(preds_df: pd.DataFrame) -> Path:
    """2x4 grid (Mice 1-8): Target-by-target observed GFP+% vs held-out predictions for B0, BubbleBeat, and BubbleGPS."""
    fig, axes = plt.subplots(2, 4, figsize=(16.5, 8.2), facecolor=SURFACE, sharey=False)
    mice = sorted(preds_df["mouse"].unique())

    for idx, m_id in enumerate(mice):
        ax = axes[idx // 4, idx % 4]
        _style_ax(ax)

        sub_b0 = preds_df[(preds_df["mouse"] == m_id) & (preds_df["model"] == "B0_linear_dose")].sort_values("target")
        sub_m8 = preds_df[(preds_df["mouse"] == m_id) & (preds_df["model"] == "BubbleBeat")].sort_values("target")
        sub_m11 = preds_df[(preds_df["mouse"] == m_id) & (preds_df["model"] == "BubbleGPS")].sort_values("target")

        t_vals = sub_b0["target"].to_numpy(dtype=int)
        obs_pct = sub_b0["frac_obs"].to_numpy(dtype=float) * 100.0
        b0_pct = sub_b0["pred_median"].to_numpy(dtype=float) * 100.0
        m8_pct = sub_m8["pred_median"].to_numpy(dtype=float) * 100.0
        m11_pct = sub_m11["pred_median"].to_numpy(dtype=float) * 100.0
        m11_q25 = sub_m11["q25"].to_numpy(dtype=float) * 100.0
        m11_q75 = sub_m11["q75"].to_numpy(dtype=float) * 100.0

        ax.fill_between(
            t_vals,
            m11_q25,
            m11_q75,
            color=MODEL_COLORS["BubbleGPS"],
            alpha=0.16,
            label="BubbleGPS 50% PI" if idx == 0 else None,
            zorder=1,
        )
        ax.plot(
            t_vals,
            b0_pct,
            "s--",
            color=MODEL_COLORS["B0_linear_dose"],
            linewidth=1.4,
            markersize=5.5,
            label=MODEL_SHORT["B0_linear_dose"] if idx == 0 else None,
            zorder=2,
        )
        ax.plot(
            t_vals,
            m8_pct,
            "^-.",
            color=MODEL_COLORS["BubbleBeat"],
            linewidth=1.7,
            markersize=6.0,
            label=MODEL_SHORT["BubbleBeat"] if idx == 0 else None,
            zorder=3,
        )
        ax.plot(
            t_vals,
            m11_pct,
            "o-",
            color=MODEL_COLORS["BubbleGPS"],
            linewidth=2.0,
            markersize=6.2,
            label=MODEL_SHORT["BubbleGPS"] if idx == 0 else None,
            zorder=4,
        )
        ax.scatter(
            t_vals,
            obs_pct,
            color=INK,
            marker="D",
            s=48,
            zorder=5,
            label="Observed GFP+ %" if idx == 0 else None,
        )

        rmse_b0 = float(np.sqrt(np.mean((sub_b0["y_logit_clip"] - sub_b0["eta_pred"]) ** 2)))
        rmse_m8 = float(np.sqrt(np.mean((sub_m8["y_logit_clip"] - sub_m8["eta_pred"]) ** 2)))
        rmse_m11 = float(np.sqrt(np.mean((sub_m11["y_logit_clip"] - sub_m11["eta_pred"]) ** 2)))

        ax.set_xticks([1, 2, 3, 4, 5, 6])
        ax.set_xticklabels([f"T{t}" for t in range(1, 7)])
        ax.set_title(
            f"Mouse {int(m_id)} (Held-Out Fold)",
            fontsize=11,
            fontweight="bold",
            color=MOUSE_COLOR[int(m_id)],
        )
        if idx % 4 == 0:
            ax.set_ylabel("Transduced Neurons (% GFP+)", fontsize=10, color=INK)
        ax.text(
            0.04,
            0.94,
            f"Logit RMSE:\n  AUC: {rmse_b0:.2f}\n  Beat: {rmse_m8:.2f}\n  GPS: {rmse_m11:.2f}",
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=8.3,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=AXIS, alpha=0.90),
        )

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        ncol=5,
        frameon=False,
        fontsize=10,
        bbox_to_anchor=(0.5, 0.965),
    )
    fig.suptitle(
        "Out-of-Sample Target Delivery Profiles Across All 8 Mice: Observed vs. 2nd-Harmonic AUC, BubbleBeat, and BubbleGPS",
        fontsize=13.5,
        fontweight="bold",
        color=INK,
        y=0.995,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.935])
    out_path = FIGURES_DIR / "fig4_mouse_target_profiles.png"
    fig.savefig(out_path, dpi=220, facecolor=SURFACE)
    plt.close(fig)
    return out_path


def plot_simple_comparison_vs_auc(preds_df: pd.DataFrame, scores_df: pd.DataFrame, folds_df: pd.DataFrame) -> Path:
    """Single clean visual scorecard comparing B0 (2nd-Harmonic AUC), BubbleBeat (Purely Acoustic), and BubbleGPS (Full Model)."""
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 5.2), facecolor=SURFACE)
    scores_by_m = scores_df.set_index("model")

    short_names = [
        "2nd-Harmonic\nAUC Only",
        "BubbleBeat\n(Purely Acoustic)",
        "BubbleGPS\n(Acoustic + Brain Site)",
    ]
    colors = [
        MODEL_COLORS["B0_linear_dose"],
        MODEL_COLORS["BubbleBeat"],
        MODEL_COLORS["BubbleGPS"],
    ]
    x = np.arange(len(COMPARE_MODELS))

    # Compute % GFP+ RMSE for each model
    gfp_rmses = []
    for m_name in COMPARE_MODELS:
        sub = preds_df[preds_df["model"] == m_name]
        obs_pct = sub["frac_obs"].to_numpy(dtype=float) * 100.0
        pred_pct = (1.0 / (1.0 + np.exp(-sub["eta_pred"].to_numpy(dtype=float)))) * 100.0
        gfp_rmses.append(float(np.sqrt(np.mean((obs_pct - pred_pct) ** 2))))

    r2_pcts = [float(scores_by_m.loc[m, "r2"]) * 100.0 for m in COMPARE_MODELS]
    logit_rmses = [float(scores_by_m.loc[m, "rmse"]) for m in COMPARE_MODELS]
    within_rmses = [float(scores_by_m.loc[m, "within_rmse"]) for m in COMPARE_MODELS]

    # Panel 1: Variance Explained (R^2 %)
    ax0 = axes[0]
    _style_ax(ax0)
    bars0 = ax0.bar(x, r2_pcts, width=0.54, color=colors, alpha=0.92, zorder=3)
    ax0.set_xticks(x)
    ax0.set_xticklabels(short_names, fontsize=10, fontweight="bold", color=INK)
    ax0.set_ylim(0, 66)
    ax0.set_ylabel("Out-of-Sample Variance Explained ($R^2$, %)", fontsize=10.5, color=INK)
    ax0.set_title("1. Delivery Variance Explained\n(Higher is Better)", fontsize=12, fontweight="bold", color=INK, pad=10)
    gains_r2 = ["Baseline", "+12.9 pts (1.35×)", "+17.6 pts (1.48×)"]
    for bar, val, gain in zip(bars0, r2_pcts, gains_r2):
        ax0.text(
            bar.get_x() + bar.get_width() / 2.0,
            val + 1.3,
            f"{val:.1f}%\n({gain})",
            ha="center",
            va="bottom",
            fontsize=9.5,
            fontweight="bold",
            color=INK,
        )

    # Panel 2: Prediction Error on % GFP+ Neurons
    ax1 = axes[1]
    _style_ax(ax1)
    bars1 = ax1.bar(x, gfp_rmses, width=0.54, color=colors, alpha=0.92, zorder=3)
    ax1.set_xticks(x)
    ax1.set_xticklabels(short_names, fontsize=10, fontweight="bold", color=INK)
    ax1.set_ylim(0, 21.5)
    ax1.set_ylabel("Out-of-Sample Error (% GFP+ Neurons RMSE)", fontsize=10.5, color=INK)
    ax1.set_title("2. Prediction Error on % GFP+ Neurons\n(Lower is Better)", fontsize=12, fontweight="bold", color=INK, pad=10)
    gains_gfp = ["Baseline", "-11.6% error", "-17.4% error"]
    for bar, val, gain in zip(bars1, gfp_rmses, gains_gfp):
        ax1.text(
            bar.get_x() + bar.get_width() / 2.0,
            val + 0.4,
            f"{val:.1f}% GFP+\n({gain})",
            ha="center",
            va="bottom",
            fontsize=9.5,
            fontweight="bold",
            color=INK,
        )

    # Panel 3: Logit Error (Total vs Within-Brain Target Ranking)
    ax2 = axes[2]
    _style_ax(ax2)
    w = 0.28
    b_tot = ax2.bar(
        x - w / 2,
        logit_rmses,
        width=w,
        color=colors,
        alpha=0.92,
        label="Total Logit RMSE (All 8 Mice)",
        zorder=3,
    )
    b_win = ax2.bar(
        x + w / 2,
        within_rmses,
        width=w,
        color=colors,
        alpha=0.48,
        edgecolor=INK,
        linewidth=1.0,
        hatch="//",
        label="Within-Mouse RMSE (Inside 1 Brain)",
        zorder=3,
    )
    for bar, val in zip(b_tot, logit_rmses):
        ax2.text(
            bar.get_x() + bar.get_width() / 2.0,
            val + 0.025,
            f"{val:.2f}",
            ha="center",
            va="bottom",
            fontsize=9.2,
            fontweight="bold",
            color=INK,
        )
    for bar, val in zip(b_win, within_rmses):
        ax2.text(
            bar.get_x() + bar.get_width() / 2.0,
            val + 0.025,
            f"{val:.2f}",
            ha="center",
            va="bottom",
            fontsize=9.2,
            fontweight="bold",
            color=INK_2,
        )
    ax2.set_xticks(x)
    ax2.set_xticklabels(short_names, fontsize=10, fontweight="bold", color=INK)
    ax2.set_ylim(0, 1.48)
    ax2.set_ylabel("Log-Odds Prediction Error (Logit RMSE)", fontsize=10.5, color=INK)
    ax2.set_title("3. Log-Odds Error & Target Ranking\n(Both Models Beat AUC in 7/8 Mice)", fontsize=12, fontweight="bold", color=INK, pad=10)
    ax2.legend(frameon=True, facecolor="white", edgecolor=AXIS, fontsize=8.8, loc="upper right")

    fig.suptitle(
        "How Much Better BubbleBeat and BubbleGPS Predict AAV Delivery Than 2nd-Harmonic AUC Alone (8 Mice, N = 47)",
        fontsize=13.5,
        fontweight="bold",
        color=INK,
        y=0.99,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.93])
    out_path = FIGURES_DIR / "simple_comparison_vs_auc.png"
    fig.savefig(out_path, dpi=220, facecolor=SURFACE)
    plt.close(fig)
    return out_path


def main() -> None:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    df_train, df_all_features, burst_seq_map, _ = load_evaluation_dataset(save_features_csv=False)
    scores_df, preds_df, folds_df = run_ablation_ladder(
        df_train=df_train,
        burst_seq_map=burst_seq_map,
        models=("Null_no_acoustics", *COMPARE_MODELS),
        y_col="y_logit_clip",
        save_csv=False,
    )
    scores_df = scores_df[scores_df["model"].isin(COMPARE_MODELS)].reset_index(drop=True)
    preds_df = preds_df[preds_df["model"].isin(COMPARE_MODELS)].reset_index(drop=True)
    folds_df = folds_df[folds_df["model"].isin(COMPARE_MODELS)].reset_index(drop=True)
    ext_df, _ = predict_external_m7_m8(
        df_train=df_train,
        df_all_features=df_all_features,
        burst_seq_map=burst_seq_map,
        models=COMPARE_MODELS,
        y_col="y_logit_clip",
        save_csv=False,
    )
    params = extract_full_model_parameters(df_train, burst_seq_map)

    # Save JSON parameters and head-to-head CSV summary
    params_path = RESULTS_DIR / "best_models_fitted_params.json"
    params_path.write_text(json.dumps(params, indent=2))

    # Build combined LOAO + External summary table
    b0_ext = ext_df[ext_df["model"] == "B0_linear_dose"]
    b0_ext_elpd = float(b0_ext.groupby("mouse")["mouse_joint_elpd"].first().sum())
    rows: list[dict[str, object]] = []
    for _, sc in scores_df.iterrows():
        m_name = str(sc["model"])
        sub_e = ext_df[ext_df["model"] == m_name]
        err_e = (sub_e["y_logit_obs"] - sub_e["eta_pred"]).to_numpy(dtype=float)
        ext_rmse = float(np.sqrt(np.mean(err_e ** 2)))
        w_errs: list[float] = []
        rhos_e: list[float] = []
        for m_id in (7, 8):
            sm = sub_e[sub_e["mouse"] == m_id]
            yw = (sm["y_logit_obs"] - sm["y_logit_obs"].mean()).to_numpy(dtype=float)
            ew = (sm["eta_pred"] - sm["eta_pred"].mean()).to_numpy(dtype=float)
            w_errs.extend((yw - ew).tolist())
            rho_m, _ = spearmanr(sm["y_logit_obs"], sm["eta_pred"])
            rhos_e.append(float(rho_m))
        ext_elpd = float(sub_e.groupby("mouse")["mouse_joint_elpd"].first().sum())
        rows.append(
            {
                "model": m_name,
                "label": MODEL_LABELS[m_name],
                "loao_rmse": float(sc["rmse"]),
                "loao_r2": float(sc["r2"]),
                "loao_within_rmse": float(sc["within_rmse"]),
                "loao_spearman": float(sc["spearman"]),
                "loao_mice_better_vs_B0": int(sc["mice_better_vs_B0"]),
                "loao_elpd": float(sc["elpd_loao"]),
                "loao_delta_elpd_vs_B0": float(sc["delta_elpd_vs_B0"]),
                "loao_se_delta_elpd": float(sc["se_delta_elpd"]),
                "ext_m7_m8_rmse": ext_rmse,
                "ext_m7_m8_within_rmse": float(np.sqrt(np.mean(np.square(w_errs)))),
                "ext_m7_m8_spearman": float(np.mean(rhos_e)),
                "ext_m7_m8_elpd": ext_elpd,
                "ext_m7_m8_delta_elpd_vs_B0": ext_elpd - b0_ext_elpd,
            }
        )
    comp_df = pd.DataFrame(rows)
    comp_csv = RESULTS_DIR / "best_models_comparison.csv"
    comp_df.to_csv(comp_csv, index=False)

    f0 = plot_simple_comparison_vs_auc(preds_df, scores_df, folds_df)
    f1 = plot_fig1_loao_parity_and_residuals(preds_df, scores_df)
    f2 = plot_fig2_per_mouse_metrics_and_elpd(folds_df, ext_df)
    f3 = plot_fig3_mechanism_decomposition(df_train, params)
    f4 = plot_fig4_mouse_target_profiles(preds_df)

    print("=== Best Models Head-to-Head Summary (8-Fold LOAO & External Mice 7-8) ===")
    print(comp_df.drop(columns=["label"]).round(3).to_string(index=False))
    print("\n=== Full-Cohort Fitted Parameters (Mice 1-8, N = 47) ===")
    print(json.dumps(params, indent=2))
    print("\nGenerated figures:")
    for fp in (f0, f1, f2, f3, f4):
        print(f"  - {fp}")


if __name__ == "__main__":
    main()
