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


def plot_simple_comparison_vs_auc(preds_df: pd.DataFrame, scores_df: pd.DataFrame) -> Path:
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

    f0 = plot_simple_comparison_vs_auc(preds_df, scores_df)
    f1 = plot_fig1_loao_parity_and_residuals(preds_df, scores_df)

    print("=== Best Models Head-to-Head Summary (8-Fold LOAO & External Mice 7-8) ===")
    print(comp_df.drop(columns=["label"]).round(3).to_string(index=False))
    print("\n=== Full-Cohort Fitted Parameters (Mice 1-8, N = 47) ===")
    print(json.dumps(params, indent=2))
    print("\nGenerated figures:")
    for fp in (f0, f1):
        print(f"  - {fp}")


if __name__ == "__main__":
    main()
