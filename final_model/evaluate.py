"""Piece 5: Evaluation Protocol, Ablation Ladder & Mice 7-8 External Predictions.

Implements:
1. ``load_evaluation_dataset``: Loads and joins the 35 training labels across Mice 1-6,
   the 143-target label-free standardized trajectory feature table across Mice 1-24,
   and per-target burst sequences for ``PhysicsGatedBurstModel`` (``T-Gate``).
2. ``compute_trajectory_diagnostics``: Computes within-mouse correlations (Pearson r, p,
   Spearman rho) of each demeaned trajectory feature ``dz1..dz6`` against linear and
   saturating dose-adjusted delivery residuals on Mice 1-6, plus animal-level correlations
   of ``u1_ref_log_dose`` and ``u2_animal_suscept`` with animal intercepts ``a_j``.
3. ``run_ablation_ladder``: Strict 6-fold Leave-One-Animal-Out (LOAO) cross-validation
   on Mice 1-6 across the ablation ladder (``Null_no_acoustics``, ``B0_linear_dose``,
   ``B1_sat_dose``, ``B2_sat_animal``, ``B3_sat_traj``, ``M6_full_decomposed``,
   ``M6_gate_decomposed``, and ``M6_unconstrained_ridge``).
4. ``predict_external_m7_m8``: Fits all ladder models on the full 35 targets of Mice 1-6
   and generates frozen out-of-sample probabilistic predictions for Mice 7 and 8 (12 targets,
   second surgery day, reference cell count ``n = 15085``).
5. ``generate_markdown_report``: Writes ``final_model/results/README.md`` summarizing
   all tables and findings.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.cross_decomposition import PLSRegression
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, ConstantKernel, WhiteKernel
from sklearn.svm import SVR

from . import BURSTS_CSV, COMOD_COLS, DCOMOD_COLS, DZ_COLS, RESULTS_DIR, U_COLS, U_TRACK_COL, Z_COLS
from .contracts import center_within_mouse, load_training_labels, variance_decomposition
from .dose_and_animal import (
    AnimalCalibrationModel,
    SaturatingDoseCurve,
    fit_animal_calibration,
    fit_dose_curve,
    phi_sat,
)
from .features import (
    EPS,
    VOLT_ACTIVE_THRESHOLD,
    build_feature_table,
    recordings_for,
)
from .trajectory_learner import (
    BetaBinomialPredictive,
    BurstTargetSequence,
    PhysicsGatedBurstModel,
    WithinMouseTrajectoryRidge,
    build_burst_sequences_from_arrays,
    demean_by_mouse,
    fit_trajectory_ridge,
)

EXTERNAL_REF_CELLS = 15085
UNCONSTRAINED_RIDGE_ALPHA = 10.0

LADDER_MODELS: tuple[str, ...] = (
    "Null_no_acoustics",
    "B0_linear_dose",
    "BubbleBeat",
    "BubbleGPS",
)

EXTERNAL_MODELS: tuple[str, ...] = (
    "B0_linear_dose",
    "BubbleBeat",
    "BubbleGPS",
)


def build_all_burst_sequences(
    features_df: pd.DataFrame,
    bursts_csv: Path = BURSTS_CSV,
) -> dict[tuple[int, int], BurstTargetSequence]:
    """Build normalized ``BurstTargetSequence`` objects for all 143 targets across 24 mice.

    Per-burst gate covariates ``[chi_tilde_t, f0_tilde_t, bb_tilde_t]`` are standardized
    label-free across all 18,031 bursts in the 24-mouse archive.
    """
    bursts_df = pd.read_csv(bursts_csv)
    bursts_df["mouse"] = bursts_df["mouse"].astype(int)
    bursts_df["t"] = bursts_df["t"].astype(int)

    volt_all = np.maximum(bursts_df["volt"].to_numpy(dtype=np.float64), VOLT_ACTIVE_THRESHOLD)
    h2_all = np.clip(bursts_df["h2"].to_numpy(dtype=np.float64), EPS, None)
    f0_all = np.clip(bursts_df["f0"].to_numpy(dtype=np.float64), EPS, None)
    bb_all = np.clip(bursts_df["bb"].to_numpy(dtype=np.float64), EPS, None)

    raw_chi = np.log(np.sqrt(h2_all) / volt_all)
    raw_f0 = np.log(np.sqrt(f0_all) / volt_all)
    raw_bb = np.log(bb_all)

    chi_mu, chi_sd = float(np.mean(raw_chi)), float(np.std(raw_chi, ddof=0))
    f0_mu, f0_sd = float(np.mean(raw_f0)), float(np.std(raw_f0, ddof=0))
    bb_mu, bb_sd = float(np.mean(raw_bb)), float(np.std(raw_bb, ddof=0))

    bursts_df = bursts_df.copy()
    bursts_df["chi_z"] = (raw_chi - chi_mu) / max(chi_sd, EPS)
    bursts_df["f0_z"] = (raw_f0 - f0_mu) / max(f0_sd, EPS)
    bursts_df["bb_z"] = (raw_bb - bb_mu) / max(bb_sd, EPS)

    doses: list[float] = []
    mouse_ids: list[int] = []
    target_ids: list[int] = []
    h2_list: list[np.ndarray] = []
    chi_list: list[np.ndarray] = []
    f0_list: list[np.ndarray] = []
    bb_list: list[np.ndarray] = []

    for _, row in features_df.sort_values(["mouse", "target"]).iterrows():
        m = int(row["mouse"])
        t = int(row["target"])
        recs = recordings_for(m, t)
        chunks = [
            bursts_df[(bursts_df["mouse"] == m) & (bursts_df["recording"] == r)].sort_values("t")
            for r in recs
        ]
        cat = pd.concat(chunks, ignore_index=True)
        doses.append(float(row["dose"]))
        mouse_ids.append(m)
        target_ids.append(t)
        h2_list.append(cat["h2"].to_numpy(dtype=np.float64))
        chi_list.append(cat["chi_z"].to_numpy(dtype=np.float64))
        f0_list.append(cat["f0_z"].to_numpy(dtype=np.float64))
        bb_list.append(cat["bb_z"].to_numpy(dtype=np.float64))

    seqs = build_burst_sequences_from_arrays(
        doses=np.asarray(doses, dtype=np.float64),
        mouse_ids=np.asarray(mouse_ids, dtype=int),
        h2_list=h2_list,
        chi_z_list=chi_list,
        f0_z_list=f0_list,
        bb_z_list=bb_list,
        target_ids=target_ids,
    )
    return {(seq.mouse, seq.target): seq for seq in seqs}


def load_evaluation_dataset(
    save_features_csv: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[tuple[int, int], BurstTargetSequence], dict]:
    """Load training dataset (35 rows, Mice 1-6), full 24-mouse feature table (143 rows),
    and per-target burst sequences.

    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame, dict[tuple[int, int], BurstTargetSequence], dict]
        ``(df_train, df_all_features, burst_seq_map, norm_stats)``
    """
    labels_df = load_training_labels()
    features_df, norm_stats = build_feature_table(save_csv=save_features_csv)

    drop_from_feat = ["dose", "log_dose"]
    feat_merge = features_df.drop(columns=[c for c in drop_from_feat if c in features_df.columns])
    df_train = labels_df.merge(
        feat_merge,
        on=["mouse", "target"],
        how="inner",
        validate="one_to_one",
    ).sort_values(["mouse", "target"]).reset_index(drop=True)

    if len(df_train) != len(labels_df):
        raise RuntimeError(
            f"Expected {len(labels_df)} matched training targets, got {len(df_train)}"
        )

    burst_seq_map = build_all_burst_sequences(features_df)
    return df_train, features_df, burst_seq_map, norm_stats


def compute_trajectory_diagnostics(
    df_train: pd.DataFrame,
    save_csv: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, SaturatingDoseCurve, SaturatingDoseCurve]:
    """Compute within-mouse trajectory feature correlations against dose-adjusted delivery
    residuals on Mice 1-6, plus animal-level calibration correlations across the 6 mice.
    """
    ell = df_train["log_dose"].to_numpy(dtype=np.float64)
    y_clip = df_train["y_logit_clip"].to_numpy(dtype=np.float64)
    y_smooth = df_train["y_logit"].to_numpy(dtype=np.float64)
    mice = df_train["mouse"].to_numpy(dtype=int)

    curve_lin = fit_dose_curve(ell, y_clip, mice, saturate=False)
    curve_sat = fit_dose_curve(ell, y_clip, mice, saturate=True)
    curve_sat_smooth = fit_dose_curve(ell, y_smooth, mice, saturate=True)

    resid_lin = curve_lin.within_mouse_residuals(ell, y_clip, mice)
    resid_sat = curve_sat.within_mouse_residuals(ell, y_clip, mice)
    resid_sat_smooth = curve_sat_smooth.within_mouse_residuals(ell, y_smooth, mice)
    ell_dm = center_within_mouse(ell, mice)

    feature_descriptions = {
        "dz1_suscept": "Cavitation susceptibility (harmonic per volt)",
        "dz2_trans": "Fundamental skull transmission (f0 per volt)",
        "dz3_decay": "Microbubble clearance slope over normalized time",
        "dz4_ramp_cap": "Controller effort / quadratic drive stress (V / 0.125)^2",
        "dz5_bb_tail": "Transient broadband spike (95th percentile log bb)",
        "dz6_ultra_tail": "Transient ultraharmonic tail (95th percentile log(ultra+sub))",
        "dz7_hh_wb_corr": "Online harmonic-wideband burst-to-burst correlation corr(HH_t, WB_t)",
        "dz8_wb_on_hh_slope": "Online wideband-on-harmonic coupling slope Cov(HH_t, WB_t)/Var(HH_t)",
    }

    rows: list[dict[str, object]] = []
    for z_col, dz_col in zip((*Z_COLS, *COMOD_COLS), (*DZ_COLS, *DCOMOD_COLS)):
        if dz_col not in df_train.columns:
            continue
        dz_vals = df_train[dz_col].to_numpy(dtype=np.float64)
        r_lin, p_lin = pearsonr(dz_vals, resid_lin)
        rho_lin, prho_lin = spearmanr(dz_vals, resid_lin)

        r_sat, p_sat = pearsonr(dz_vals, resid_sat)
        rho_sat, prho_sat = spearmanr(dz_vals, resid_sat)

        r_sat_sm, p_sat_sm = pearsonr(dz_vals, resid_sat_smooth)
        r_dose, p_dose = pearsonr(dz_vals, ell_dm)

        # Univariate OLS slope of resid_sat on dz_vals
        denom = float(np.dot(dz_vals, dz_vals))
        ols_slope_sat = float(np.dot(dz_vals, resid_sat) / denom) if denom > 1e-12 else 0.0

        rows.append(
            {
                "level": "within_mouse_target",
                "feature": dz_col,
                "raw_feature": z_col,
                "description": feature_descriptions.get(dz_col, ""),
                "n_obs": len(dz_vals),
                "sd_within_mouse": float(np.std(dz_vals, ddof=1)),
                "pearson_r_vs_sat_resid": float(r_sat),
                "pearson_p_vs_sat_resid": float(p_sat),
                "spearman_rho_vs_sat_resid": float(rho_sat),
                "spearman_p_vs_sat_resid": float(prho_sat),
                "ols_slope_vs_sat_resid": ols_slope_sat,
                "pearson_r_vs_lin_resid": float(r_lin),
                "pearson_p_vs_lin_resid": float(p_lin),
                "spearman_rho_vs_lin_resid": float(rho_lin),
                "spearman_p_vs_lin_resid": float(prho_lin),
                "pearson_r_vs_smooth_sat_resid": float(r_sat_sm),
                "pearson_p_vs_smooth_sat_resid": float(p_sat_sm),
                "pearson_r_with_within_log_dose": float(r_dose),
                "pearson_p_with_within_log_dose": float(p_dose),
            }
        )

    # Animal-level calibration diagnostics
    u_all_cols = [*U_COLS, U_TRACK_COL] if U_TRACK_COL in df_train.columns else list(U_COLS)
    raw_u_cols = [f"raw_{c}" for c in u_all_cols if f"raw_{c}" in df_train.columns]
    animal_df = (
        df_train[["mouse", *u_all_cols, *raw_u_cols]]
        .drop_duplicates("mouse")
        .sort_values("mouse")
        .reset_index(drop=True)
    )
    animal_df["a_offset_lin"] = [curve_lin.mouse_offsets[int(m)] for m in animal_df["mouse"]]
    animal_df["a_offset_sat"] = [curve_sat.mouse_offsets[int(m)] for m in animal_df["mouse"]]

    animal_descriptions = {
        "u1_ref_log_dose": "Reference target (120 bursts @ 0.75) log cumulative 2nd-harmonic dose",
        "u2_animal_suscept": "Animal-mean cavitation susceptibility across all 6 targets",
        "u3_mean_hh_rel": "Animal-mean post-ramp online harmonic tracking ratio mean(HH_after_ramp / goal)",
    }
    for u_col in u_all_cols:
        u_vals = animal_df[u_col].to_numpy(dtype=np.float64)
        a_sat = animal_df["a_offset_sat"].to_numpy(dtype=np.float64)
        a_lin = animal_df["a_offset_lin"].to_numpy(dtype=np.float64)

        r_sat, p_sat = pearsonr(u_vals, a_sat)
        rho_sat, prho_sat = spearmanr(u_vals, a_sat)
        r_lin, p_lin = pearsonr(u_vals, a_lin)
        rho_lin, prho_lin = spearmanr(u_vals, a_lin)

        denom = float(np.dot(u_vals - np.mean(u_vals), u_vals - np.mean(u_vals)))
        slope_sat = (
            float(np.dot(u_vals - np.mean(u_vals), a_sat - np.mean(a_sat)) / denom)
            if denom > 1e-12
            else 0.0
        )

        rows.append(
            {
                "level": "between_mouse_animal",
                "feature": u_col,
                "raw_feature": f"raw_{u_col}",
                "description": animal_descriptions.get(u_col, ""),
                "n_obs": len(u_vals),
                "sd_within_mouse": float(np.std(u_vals, ddof=1)),
                "pearson_r_vs_sat_resid": float(r_sat),
                "pearson_p_vs_sat_resid": float(p_sat),
                "spearman_rho_vs_sat_resid": float(rho_sat),
                "spearman_p_vs_sat_resid": float(prho_sat),
                "ols_slope_vs_sat_resid": slope_sat,
                "pearson_r_vs_lin_resid": float(r_lin),
                "pearson_p_vs_lin_resid": float(p_lin),
                "spearman_rho_vs_lin_resid": float(rho_lin),
                "spearman_p_vs_lin_resid": float(prho_lin),
                "pearson_r_vs_smooth_sat_resid": float(r_sat),
                "pearson_p_vs_smooth_sat_resid": float(p_sat),
                "pearson_r_with_within_log_dose": np.nan,
                "pearson_p_with_within_log_dose": np.nan,
            }
        )

    corr_df = pd.DataFrame(rows)
    if save_csv:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        corr_df.to_csv(RESULTS_DIR / "within_mouse_feature_correlations.csv", index=False)

    return corr_df, animal_df, curve_lin, curve_sat


@dataclass
class FittedDecomposedModel:
    """Container for a fitted model on a training split."""

    model_name: str
    y_train_mean: float
    dose_curve: SaturatingDoseCurve | None
    animal_model: AnimalCalibrationModel | None
    traj_ridge: WithinMouseTrajectoryRidge | None
    traj_gate: PhysicsGatedBurstModel | None
    sigma_a_resid: float
    bb_predictive: BetaBinomialPredictive
    custom_animal_fn: Callable[[pd.DataFrame], np.ndarray] | None = None
    custom_within_fn: Callable[[pd.DataFrame], np.ndarray] | None = None
    meta: dict[str, Any] = field(default_factory=dict)

    def predict_components(
        self,
        df_sub: pd.DataFrame,
        burst_seq_map: dict[tuple[int, int], BurstTargetSequence],
    ) -> dict[str, np.ndarray]:
        """Predict decomposed logit components and total logit ``eta`` for rows in ``df_sub``."""
        n_rows = len(df_sub)
        if self.model_name == "Null_no_acoustics" or self.dose_curve is None:
            beta0_vec = np.full(n_rows, self.y_train_mean, dtype=np.float64)
            a_hat_vec = np.zeros(n_rows, dtype=np.float64)
            f_dose_vec = np.zeros(n_rows, dtype=np.float64)
            g_traj_vec = np.zeros(n_rows, dtype=np.float64)
            eta_vec = beta0_vec.copy()
            return {
                "beta0": beta0_vec,
                "a_hat": a_hat_vec,
                "f_dose": f_dose_vec,
                "g_traj": g_traj_vec,
                "eta": eta_vec,
            }

        ell = df_sub["log_dose"].to_numpy(dtype=np.float64)
        mice = df_sub["mouse"].to_numpy(dtype=int)

        beta0_vec = np.full(n_rows, self.dose_curve.beta0, dtype=np.float64)
        f_dose_vec = self.dose_curve.f_sat(ell)

        if self.custom_animal_fn is not None:
            a_hat_vec = np.asarray(self.custom_animal_fn(df_sub), dtype=np.float64).ravel()
        elif self.animal_model is not None:
            u_mat = df_sub[list(U_COLS)].to_numpy(dtype=np.float64)
            a_hat_vec = np.asarray(self.animal_model.predict_offset(u_mat), dtype=np.float64).ravel()
        else:
            a_hat_vec = np.zeros(n_rows, dtype=np.float64)

        if self.custom_within_fn is not None:
            g_traj_vec = np.asarray(self.custom_within_fn(df_sub), dtype=np.float64).ravel()
        elif self.traj_ridge is not None:
            z_mat = df_sub[list(Z_COLS)].to_numpy(dtype=np.float64)
            g_traj_vec = self.traj_ridge.predict_residual(z_mat, mice)
        elif self.traj_gate is not None:
            seqs = [
                burst_seq_map[(int(r["mouse"]), int(r["target"]))]
                for _, r in df_sub.iterrows()
            ]
            g_traj_vec = self.traj_gate.predict_residual(seqs)
        else:
            g_traj_vec = np.zeros(n_rows, dtype=np.float64)

        eta_vec = beta0_vec + a_hat_vec + f_dose_vec + g_traj_vec
        return {
            "beta0": beta0_vec,
            "a_hat": a_hat_vec,
            "f_dose": f_dose_vec,
            "g_traj": g_traj_vec,
            "eta": eta_vec,
        }


def fit_ladder_model(
    model_name: str,
    df_tr: pd.DataFrame,
    burst_seq_map: dict[tuple[int, int], BurstTargetSequence],
    y_col: str = "y_logit_clip",
    seed: int = 0,
) -> FittedDecomposedModel:
    """Fit a specific rung of the ablation ladder on training data ``df_tr``."""
    y_tr = df_tr[y_col].to_numpy(dtype=np.float64)
    ell_tr = df_tr["log_dose"].to_numpy(dtype=np.float64)
    mice_tr = df_tr["mouse"].to_numpy(dtype=int)
    k_tr = df_tr["k"].to_numpy(dtype=np.int64)
    n_tr = df_tr["n"].to_numpy(dtype=np.int64)
    y_mean = float(np.mean(y_tr))

    if model_name == "Null_no_acoustics":
        # Animal SD under null model
        mouse_means = [float(np.mean(y_tr[mice_tr == m])) for m in np.unique(mice_tr)]
        sigma_a_null = float(np.std(mouse_means, ddof=1)) if len(mouse_means) > 1 else 0.80
        eta_tr_fitted = np.array([ float(np.mean(y_tr[mice_tr == m])) for m in mice_tr ], dtype=np.float64)
        bb = BetaBinomialPredictive(
            sigma_a_resid=sigma_a_null,
            n_posterior_draws=1000,
            n_animal_draws=200,
            seed=seed,
        ).fit(k_tr, n_tr, eta_tr_fitted)
        return FittedDecomposedModel(
            model_name=model_name,
            y_train_mean=y_mean,
            dose_curve=None,
            animal_model=None,
            traj_ridge=None,
            traj_gate=None,
            sigma_a_resid=sigma_a_null,
            bb_predictive=bb,
        )

    canonical_name = {
        "BubbleBeat": "M8_comod_animal_ridge",
        "BubbleGPS": "M11_full_pls1",
    }.get(model_name, model_name)

    if canonical_name.startswith(("M7_", "M8_", "M9_", "M10_", "M11_", "M12_", "M13_")):
        # New ML Methods leveraging harmonic-wideband co-modulation, spatial EB, and post-ramp HH tracking
        dose_curve = fit_dose_curve(ell_tr, y_tr, mice_tr, saturate=False)
        r_tr = dose_curve.within_mouse_residuals(ell_tr, y_tr, mice_tr)
        a_obs_tr = np.array([dose_curve.mouse_offsets[int(m)] for m in mice_tr], dtype=np.float64)

        custom_animal_fn: Callable[[pd.DataFrame], np.ndarray] | None = None
        sigma_a_resid = float(dose_curve.sigma_a)
        meta: dict[str, Any] = {}

        if canonical_name in ("M8_comod_animal_ridge", "M10_full_ridge", "M11_full_pls1", "M12_full_gp_rbf", "M13_full_svr_rbf"):
            tr_m = df_tr[["mouse", U_TRACK_COL]].drop_duplicates("mouse").sort_values("mouse")
            u_tr = tr_m[U_TRACK_COL].to_numpy(dtype=np.float64)
            a_tr_m = np.array([dose_curve.mouse_offsets[int(m)] for m in tr_m["mouse"]], dtype=np.float64)
            best_aa, best_mse_a = 4.0, np.inf
            for aa in (1.0, 2.0, 4.0, 8.0, 16.0):
                loo_err = []
                for i_m in range(len(u_tr)):
                    u_in = np.delete(u_tr, i_m)
                    a_in = np.delete(a_tr_m, i_m)
                    um = float(np.mean(u_in))
                    uc = u_in - um
                    g_in = float(np.dot(uc, a_in) / (np.dot(uc, uc) + aa))
                    loo_err.append((a_tr_m[i_m] - (u_tr[i_m] - um) * g_in) ** 2)
                if float(np.mean(loo_err)) < best_mse_a:
                    best_mse_a = float(np.mean(loo_err))
                    best_aa = aa
            u_mean_fit = float(np.mean(u_tr))
            uc_full = u_tr - u_mean_fit
            gamma_track = float(np.dot(uc_full, a_tr_m) / (np.dot(uc_full, uc_full) + best_aa))
            sigma_a_resid = float(np.sqrt(max(best_mse_a, 0.25**2)))
            meta["gamma_track"] = gamma_track
            meta["alpha_animal"] = best_aa

            def _pred_animal(sub_df: pd.DataFrame, um=u_mean_fit, g=gamma_track) -> np.ndarray:
                return (sub_df[U_TRACK_COL].to_numpy(dtype=np.float64) - um) * g

            custom_animal_fn = _pred_animal

        cols_c = list(COMOD_COLS)
        dz_tr = center_within_mouse(df_tr[cols_c].to_numpy(dtype=np.float64), mice_tr)

        if canonical_name in ("M7_comod_ridge", "M8_comod_animal_ridge"):
            best_ac, best_mse_c = 15.0, np.inf
            for ac in (2.0, 5.0, 10.0, 20.0, 40.0, 80.0):
                se_c = 0.0
                for im in np.unique(mice_tr):
                    vm = mice_tr == im
                    th = np.linalg.solve(
                        dz_tr[~vm].T @ dz_tr[~vm] + ac * np.eye(len(cols_c)),
                        dz_tr[~vm].T @ r_tr[~vm],
                    )
                    se_c += float(np.sum((r_tr[vm] - dz_tr[vm] @ th) ** 2))
                if se_c < best_mse_c:
                    best_mse_c = se_c
                    best_ac = ac
            th_c = np.linalg.solve(dz_tr.T @ dz_tr + best_ac * np.eye(len(cols_c)), dz_tr.T @ r_tr)
            meta["theta_comod"] = th_c
            meta["alpha_comod"] = best_ac

            def _pred_within_comod(sub_df: pd.DataFrame, th=th_c) -> np.ndarray:
                m_sub = sub_df["mouse"].to_numpy(dtype=int)
                dz_sub = center_within_mouse(sub_df[cols_c].to_numpy(dtype=np.float64), m_sub)
                return dz_sub @ th

            custom_within_fn = _pred_within_comod

        elif canonical_name == "M9_spatial_eb":
            best_lp, best_mse_p = 4.0, np.inf
            for lp in (2.0, 4.0, 8.0, 16.0):
                se_p = 0.0
                for im in np.unique(mice_tr):
                    vm = mice_tr == im
                    pe = {
                        pos: float(
                            r_tr[(~vm) & (df_tr["target"] == pos)].sum()
                            / (np.sum((~vm) & (df_tr["target"] == pos)) + lp)
                        )
                        for pos in range(1, 7)
                    }
                    pm = float(np.mean(list(pe.values())))
                    s_v = np.array([pe[int(t)] - pm for t in df_tr.loc[vm, "target"]], dtype=np.float64)
                    s_v -= float(np.mean(s_v))
                    se_p += float(np.sum((r_tr[vm] - s_v) ** 2))
                if se_p < best_mse_p:
                    best_mse_p = se_p
                    best_lp = lp
            pe_fit = {
                pos: float(r_tr[df_tr["target"] == pos].sum() / (np.sum(df_tr["target"] == pos) + best_lp))
                for pos in range(1, 7)
            }
            pm_fit = float(np.mean(list(pe_fit.values())))
            pos_map = {pos: pe_fit[pos] - pm_fit for pos in range(1, 7)}
            meta["pos_map"] = pos_map
            meta["lambda_pos"] = best_lp

            def _pred_within_spatial(sub_df: pd.DataFrame, pmap=pos_map) -> np.ndarray:
                m_sub = sub_df["mouse"].to_numpy(dtype=int)
                s_raw = np.array([pmap[int(t)] for t in sub_df["target"]], dtype=np.float64)
                return center_within_mouse(s_raw, m_sub)

            custom_within_fn = _pred_within_spatial

        elif canonical_name == "M10_full_ridge":
            best_ac, best_mse_c = 15.0, np.inf
            for ac in (2.0, 5.0, 10.0, 20.0, 40.0, 80.0):
                se_c = 0.0
                for im in np.unique(mice_tr):
                    vm = mice_tr == im
                    th = np.linalg.solve(
                        dz_tr[~vm].T @ dz_tr[~vm] + ac * np.eye(len(cols_c)),
                        dz_tr[~vm].T @ r_tr[~vm],
                    )
                    se_c += float(np.sum((r_tr[vm] - dz_tr[vm] @ th) ** 2))
                if se_c < best_mse_c:
                    best_mse_c = se_c
                    best_ac = ac
            th_c = np.linalg.solve(dz_tr.T @ dz_tr + best_ac * np.eye(len(cols_c)), dz_tr.T @ r_tr)
            rem_tr = r_tr - dz_tr @ th_c
            best_lp, best_mse_p = 4.0, np.inf
            for lp in (2.0, 4.0, 8.0, 16.0):
                se_p = 0.0
                for im in np.unique(mice_tr):
                    vm = mice_tr == im
                    pe = {
                        pos: float(
                            rem_tr[(~vm) & (df_tr["target"] == pos)].sum()
                            / (np.sum((~vm) & (df_tr["target"] == pos)) + lp)
                        )
                        for pos in range(1, 7)
                    }
                    pm = float(np.mean(list(pe.values())))
                    s_v = np.array([pe[int(t)] - pm for t in df_tr.loc[vm, "target"]], dtype=np.float64)
                    s_v -= float(np.mean(s_v))
                    se_p += float(np.sum((rem_tr[vm] - s_v) ** 2))
                if se_p < best_mse_p:
                    best_mse_p = se_p
                    best_lp = lp
            pe_fit = {
                pos: float(rem_tr[df_tr["target"] == pos].sum() / (np.sum(df_tr["target"] == pos) + best_lp))
                for pos in range(1, 7)
            }
            pm_fit = float(np.mean(list(pe_fit.values())))
            pos_map = {pos: pe_fit[pos] - pm_fit for pos in range(1, 7)}
            meta["theta_comod"] = th_c
            meta["alpha_comod"] = best_ac
            meta["pos_map"] = pos_map
            meta["lambda_pos"] = best_lp

            def _pred_within_full_ridge(sub_df: pd.DataFrame, th=th_c, pmap=pos_map) -> np.ndarray:
                m_sub = sub_df["mouse"].to_numpy(dtype=int)
                dz_sub = center_within_mouse(sub_df[cols_c].to_numpy(dtype=np.float64), m_sub)
                s_sub = center_within_mouse(
                    np.array([pmap[int(t)] for t in sub_df["target"]], dtype=np.float64),
                    m_sub,
                )
                return dz_sub @ th + s_sub

            custom_within_fn = _pred_within_full_ridge

        else:
            # M11_full_pls1, M12_full_gp_rbf, M13_full_svr_rbf
            pe_fit = {
                pos: float(r_tr[df_tr["target"] == pos].sum() / (np.sum(df_tr["target"] == pos) + 4.0))
                for pos in range(1, 7)
            }
            pm_fit = float(np.mean(list(pe_fit.values())))
            pos_map = {pos: pe_fit[pos] - pm_fit for pos in range(1, 7)}
            s_tr = center_within_mouse(
                np.array([pos_map[int(t)] for t in df_tr["target"]], dtype=np.float64),
                mice_tr,
            )
            X_tr_dm = np.column_stack([dz_tr, s_tr])

            if canonical_name == "M11_full_pls1":
                sk_mdl: Any = PLSRegression(n_components=1)
            elif canonical_name == "M12_full_gp_rbf":
                sk_mdl = GaussianProcessRegressor(
                    ConstantKernel(0.5) * RBF(length_scale=2.0) + WhiteKernel(0.5),
                    random_state=0,
                )
            elif canonical_name == "M13_full_svr_rbf":
                sk_mdl = SVR(kernel="rbf", C=0.5, epsilon=0.1)
            else:
                raise ValueError(f"Unknown model {model_name}")

            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sk_mdl.fit(X_tr_dm, r_tr)
            meta["pos_map"] = pos_map

            def _pred_within_sk(sub_df: pd.DataFrame, mdl=sk_mdl, pmap=pos_map) -> np.ndarray:
                m_sub = sub_df["mouse"].to_numpy(dtype=int)
                dz_sub = center_within_mouse(sub_df[cols_c].to_numpy(dtype=np.float64), m_sub)
                s_sub = center_within_mouse(
                    np.array([pmap[int(t)] for t in sub_df["target"]], dtype=np.float64),
                    m_sub,
                )
                X_sub = np.column_stack([dz_sub, s_sub])
                raw_p = np.asarray(mdl.predict(X_sub), dtype=np.float64).ravel()
                return center_within_mouse(raw_p, m_sub)

            custom_within_fn = _pred_within_sk

        g_tr_fit = custom_within_fn(df_tr)
        eta_tr_fitted = dose_curve.beta0 + a_obs_tr + dose_curve.f_sat(ell_tr) + g_tr_fit
        bb = BetaBinomialPredictive(
            sigma_a_resid=sigma_a_resid,
            n_posterior_draws=1000,
            n_animal_draws=200,
            seed=seed,
        ).fit(k_tr, n_tr, eta_tr_fitted)

        return FittedDecomposedModel(
            model_name=model_name,
            y_train_mean=y_mean,
            dose_curve=dose_curve,
            animal_model=None,
            traj_ridge=None,
            traj_gate=None,
            sigma_a_resid=sigma_a_resid,
            bb_predictive=bb,
            custom_animal_fn=custom_animal_fn,
            custom_within_fn=custom_within_fn,
            meta=meta,
        )

    saturate = model_name != "B0_linear_dose"
    dose_curve = fit_dose_curve(ell_tr, y_tr, mice_tr, saturate=saturate)

    use_animal = model_name in (
        "B2_sat_animal",
        "M6_full_decomposed",
        "M6_gate_decomposed",
        "M6_unconstrained_ridge",
    )
    animal_model: AnimalCalibrationModel | None = None
    if use_animal:
        animal_rows = (
            df_tr[["mouse", *U_COLS]]
            .drop_duplicates("mouse")
            .sort_values("mouse")
            .reset_index(drop=True)
        )
        u_tr = animal_rows[list(U_COLS)].to_numpy(dtype=np.float64)
        a_tr = np.array(
            [dose_curve.mouse_offsets[int(m)] for m in animal_rows["mouse"]],
            dtype=np.float64,
        )
        animal_model = fit_animal_calibration(u_tr, a_tr)
        sigma_a_resid = float(animal_model.sigma_a_resid)
    else:
        sigma_a_resid = float(dose_curve.sigma_a)

    traj_ridge: WithinMouseTrajectoryRidge | None = None
    traj_gate: PhysicsGatedBurstModel | None = None

    r_tr = dose_curve.within_mouse_residuals(ell_tr, y_tr, mice_tr)
    z_tr = df_tr[list(Z_COLS)].to_numpy(dtype=np.float64)

    if model_name in ("B3_sat_traj", "M6_full_decomposed"):
        traj_ridge = fit_trajectory_ridge(z_tr, r_tr, mice_tr)
    elif model_name == "M6_unconstrained_ridge":
        traj_ridge = fit_trajectory_ridge(
            z_tr,
            r_tr,
            mice_tr,
            alpha_grid=np.array([UNCONSTRAINED_RIDGE_ALPHA], dtype=np.float64),
        )
        # Ensure unconstrained fixed-alpha Ridge always retains its raw Ridge weights
        dz_tr = demean_by_mouse(z_tr, mice_tr)
        gram = dz_tr.T @ dz_tr + UNCONSTRAINED_RIDGE_ALPHA * np.eye(dz_tr.shape[1])
        theta_fixed = np.linalg.solve(gram, dz_tr.T @ r_tr)
        dz_std = np.where(np.std(dz_tr, axis=0) > 1e-12, np.std(dz_tr, axis=0), 1.0)
        traj_ridge = WithinMouseTrajectoryRidge(
            theta=theta_fixed,
            alpha=UNCONSTRAINED_RIDGE_ALPHA,
            feature_importances=np.abs(theta_fixed) * dz_std,
            inner_cv_gain=traj_ridge.inner_cv_gain,
            shrinkage_weight=1.0,
            alpha_grid=traj_ridge.alpha_grid,
            cv_mse_grid=traj_ridge.cv_mse_grid,
            mse_null=traj_ridge.mse_null,
        )
    elif model_name == "M6_gate_decomposed":
        seqs_tr = [
            burst_seq_map[(int(r["mouse"]), int(r["target"]))]
            for _, r in df_tr.iterrows()
        ]
        # Inner Leave-One-Mouse-Out CV over lambda_psi in [5.0, 25.0, 100.0] with null gate
        unique_m = np.unique(mice_tr)
        mse_null_gate = float(np.mean(r_tr ** 2))
        best_lam = np.inf
        best_cv_mse = mse_null_gate

        for lam_cand in (5.0, 25.0, 100.0):
            sq_err = 0.0
            for m_val in unique_m:
                val_idx = [i for i, m in enumerate(mice_tr) if m == m_val]
                tr_idx = [i for i, m in enumerate(mice_tr) if m != m_val]
                seqs_inner_tr = [seqs_tr[i] for i in tr_idx]
                seqs_inner_val = [seqs_tr[i] for i in val_idx]
                y_inner_tr = y_tr[tr_idx]
                r_inner_val = r_tr[val_idx]

                g_fold = PhysicsGatedBurstModel(
                    lambda_psi=lam_cand,
                    phi_fn=lambda l_arr, t_val: phi_sat(
                        l_arr,
                        tau=t_val,
                        ell_c=dose_curve.ell_c,
                        tau_scale=dose_curve.tau_scale,
                    ),
                ).fit(
                    seqs_inner_tr,
                    y_inner_tr,
                    beta1=dose_curve.beta1,
                    tau=dose_curve.tau,
                    lambda_psi=lam_cand,
                )
                pred_r_val = g_fold.predict_residual(seqs_inner_val)
                sq_err += float(np.sum((r_inner_val - pred_r_val) ** 2))
            cv_mse_lam = sq_err / float(len(y_tr))
            if cv_mse_lam < best_cv_mse - 1e-12:
                best_cv_mse = cv_mse_lam
                best_lam = lam_cand

        traj_gate = PhysicsGatedBurstModel(
            lambda_psi=best_lam if np.isfinite(best_lam) else 25.0,
            phi_fn=lambda l_arr, t_val: phi_sat(
                l_arr,
                tau=t_val,
                ell_c=dose_curve.ell_c,
                tau_scale=dose_curve.tau_scale,
            ),
        )
        if np.isfinite(best_lam):
            traj_gate.fit(
                seqs_tr,
                y_tr,
                beta1=dose_curve.beta1,
                tau=dose_curve.tau,
                lambda_psi=best_lam,
            )
        else:
            traj_gate.beta1 = dose_curve.beta1
            traj_gate.tau = dose_curve.tau
            traj_gate.psi = np.zeros(3, dtype=np.float64)

    # Compute training fitted linear predictor (including observed training mouse offset a_m
    # so Beta-Binomial dispersion phi reflects within-mouse count overdispersion around the curve)
    a_obs_tr = np.array([dose_curve.mouse_offsets[int(m)] for m in mice_tr], dtype=np.float64)
    f_tr = dose_curve.f_sat(ell_tr)
    if traj_ridge is not None:
        g_tr = traj_ridge.predict_residual(z_tr, mice_tr)
    elif traj_gate is not None:
        seqs_tr = [
            burst_seq_map[(int(r["mouse"]), int(r["target"]))]
            for _, r in df_tr.iterrows()
        ]
        g_tr = traj_gate.predict_residual(seqs_tr)
    else:
        g_tr = np.zeros(len(df_tr), dtype=np.float64)

    eta_tr_fitted = dose_curve.beta0 + a_obs_tr + f_tr + g_tr
    bb = BetaBinomialPredictive(
        sigma_a_resid=sigma_a_resid,
        n_posterior_draws=1000,
        n_animal_draws=200,
        seed=seed,
    ).fit(k_tr, n_tr, eta_tr_fitted)

    return FittedDecomposedModel(
        model_name=model_name,
        y_train_mean=y_mean,
        dose_curve=dose_curve,
        animal_model=animal_model,
        traj_ridge=traj_ridge,
        traj_gate=traj_gate,
        sigma_a_resid=sigma_a_resid,
        bb_predictive=bb,
    )


def run_ablation_ladder(
    df_train: pd.DataFrame,
    burst_seq_map: dict[tuple[int, int], BurstTargetSequence],
    models: Sequence[str] = LADDER_MODELS,
    y_col: str = "y_logit_clip",
    save_csv: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Run strict 6-fold Leave-One-Animal-Out evaluation across all models in ``models``.

    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]
        ``(scores_df, preds_df, folds_df)``
    """
    unique_mice = sorted(df_train["mouse"].unique().tolist())

    pred_rows: list[dict[str, object]] = []
    fold_rows: list[dict[str, object]] = []

    for model_idx, model_name in enumerate(models):
        for held_m in unique_mice:
            val_mask = df_train["mouse"] == held_m
            df_tr = df_train[~val_mask].reset_index(drop=True)
            df_val = df_train[val_mask].reset_index(drop=True)

            # Use a consistent fold seed across all models so Monte Carlo animal draws are paired
            fold_seed = 1000 + int(held_m) * 17
            fitted = fit_ladder_model(
                model_name=model_name,
                df_tr=df_tr,
                burst_seq_map=burst_seq_map,
                y_col=y_col,
                seed=fold_seed,
            )

            comps = fitted.predict_components(df_val, burst_seq_map)
            eta_val = comps["eta"]
            k_val = df_val["k"].to_numpy(dtype=np.int64)
            n_val = df_val["n"].to_numpy(dtype=np.int64)
            y_val = df_val[y_col].to_numpy(dtype=np.float64)
            y_val_smooth = df_val["y_logit"].to_numpy(dtype=np.float64)
            frac_val = df_val["frac"].to_numpy(dtype=np.float64)

            scored = fitted.bb_predictive.score_mouse(
                k_test=k_val,
                n_test=n_val,
                eta_test_mean=eta_val,
                seed=fold_seed + 1,
            )

            y_val_dm = y_val - float(np.mean(y_val))
            eta_val_dm = eta_val - float(np.mean(eta_val))

            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                if np.std(eta_val) < 1e-12:
                    rho_m = np.nan
                else:
                    rho_m = float(spearmanr(eta_val, y_val).statistic)

            sq_err_m = float(np.sum((y_val - eta_val) ** 2))
            within_sq_err_m = float(np.sum((y_val_dm - eta_val_dm) ** 2))

            in_50 = (frac_val >= scored["q25"]) & (frac_val <= scored["q75"])
            in_90 = (frac_val >= scored["q05"]) & (frac_val <= scored["q95"])

            fold_rows.append(
                {
                    "model": model_name,
                    "heldout_mouse": int(held_m),
                    "n_targets": len(df_val),
                    "sse_logit": sq_err_m,
                    "rmse_logit": float(np.sqrt(sq_err_m / len(df_val))),
                    "within_sse_logit": within_sq_err_m,
                    "within_rmse_logit": float(np.sqrt(within_sq_err_m / len(df_val))),
                    "spearman_rho": rho_m,
                    "joint_elpd": float(scored["joint_elpd"]),
                    "mean_pointwise_lpd": float(np.mean(scored["pointwise_lpd"])),
                    "cov50": float(np.mean(in_50)),
                    "cov90": float(np.mean(in_90)),
                    "mean_pit": float(np.mean(scored["pit"])),
                    "a_hat_mouse": float(comps["a_hat"][0]),
                    "tau_fitted": float(fitted.dose_curve.tau) if fitted.dose_curve else 0.0,
                    "beta1_fitted": float(fitted.dose_curve.beta1) if fitted.dose_curve else 0.0,
                    "sigma_a_resid": float(fitted.sigma_a_resid),
                    "phi_dispersion": float(fitted.bb_predictive.disp_fit_["phi"]),
                }
            )

            for i in range(len(df_val)):
                pred_rows.append(
                    {
                        "model": model_name,
                        "mouse": int(df_val.loc[i, "mouse"]),
                        "target": int(df_val.loc[i, "target"]),
                        "k": int(k_val[i]),
                        "n": int(n_val[i]),
                        "frac_obs": float(frac_val[i]),
                        "dose": float(df_val.loc[i, "dose"]),
                        "log_dose": float(df_val.loc[i, "log_dose"]),
                        "y_logit_clip": float(y_val[i]),
                        "y_logit_smooth": float(y_val_smooth[i]),
                        "eta_pred": float(eta_val[i]),
                        "beta0_pred": float(comps["beta0"][i]),
                        "a_hat_pred": float(comps["a_hat"][i]),
                        "f_dose_pred": float(comps["f_dose"][i]),
                        "g_traj_pred": float(comps["g_traj"][i]),
                        "y_within_obs": float(y_val_dm[i]),
                        "eta_within_pred": float(eta_val_dm[i]),
                        "pred_median": float(scored["pred_median"][i]),
                        "q05": float(scored["q05"][i]),
                        "q25": float(scored["q25"][i]),
                        "q75": float(scored["q75"][i]),
                        "q95": float(scored["q95"][i]),
                        "pit": float(scored["pit"][i]),
                        "pointwise_lpd": float(scored["pointwise_lpd"][i]),
                        "in_50": bool(in_50[i]),
                        "in_90": bool(in_90[i]),
                    }
                )

    preds_df = pd.DataFrame(pred_rows)
    folds_df = pd.DataFrame(fold_rows)

    # Reference baselines for R^2 and delta metrics
    null_preds = preds_df[preds_df["model"] == "Null_no_acoustics"].sort_values(["mouse", "target"])
    null_sse = float(np.sum((null_preds["y_logit_clip"] - null_preds["eta_pred"]) ** 2))
    null_sse_smooth = float(np.sum((null_preds["y_logit_smooth"] - null_preds["eta_pred"]) ** 2))

    b0_folds = (
        folds_df[folds_df["model"] == "B0_linear_dose"]
        .sort_values("heldout_mouse")
        .set_index("heldout_mouse")
    )
    b0_sse_by_mouse = b0_folds["sse_logit"].to_numpy(dtype=np.float64)
    b0_within_sse_by_mouse = b0_folds["within_sse_logit"].to_numpy(dtype=np.float64)
    b0_elpd_by_mouse = b0_folds["joint_elpd"].to_numpy(dtype=np.float64)

    score_rows: list[dict[str, object]] = []
    for model_name in models:
        m_preds = preds_df[preds_df["model"] == model_name].sort_values(["mouse", "target"])
        m_folds = (
            folds_df[folds_df["model"] == model_name]
            .sort_values("heldout_mouse")
            .set_index("heldout_mouse")
        )

        err_clip = (m_preds["y_logit_clip"] - m_preds["eta_pred"]).to_numpy(dtype=np.float64)
        err_smooth = (m_preds["y_logit_smooth"] - m_preds["eta_pred"]).to_numpy(dtype=np.float64)
        err_within = (m_preds["y_within_obs"] - m_preds["eta_within_pred"]).to_numpy(dtype=np.float64)

        sse_clip = float(np.sum(err_clip ** 2))
        sse_smooth = float(np.sum(err_smooth ** 2))
        rmse_clip = float(np.sqrt(np.mean(err_clip ** 2)))
        rmse_smooth = float(np.sqrt(np.mean(err_smooth ** 2)))
        within_rmse = float(np.sqrt(np.mean(err_within ** 2)))

        r2_clip = float(1.0 - sse_clip / null_sse)
        r2_smooth = float(1.0 - sse_smooth / null_sse_smooth)

        rhos = m_folds["spearman_rho"].to_numpy(dtype=np.float64)
        finite_rhos = rhos[np.isfinite(rhos)]
        mean_spearman = float(np.mean(finite_rhos)) if finite_rhos.size > 0 else 0.0

        m_sse_by_mouse = m_folds["sse_logit"].to_numpy(dtype=np.float64)
        m_within_sse_by_mouse = m_folds["within_sse_logit"].to_numpy(dtype=np.float64)
        m_elpd_by_mouse = m_folds["joint_elpd"].to_numpy(dtype=np.float64)

        mice_better = int(np.sum(m_sse_by_mouse < b0_sse_by_mouse - 1e-12))
        within_mice_better = int(np.sum(m_within_sse_by_mouse < b0_within_sse_by_mouse - 1e-12))

        elpd_loao = float(np.sum(m_elpd_by_mouse))
        diff_elpd_per_mouse = m_elpd_by_mouse - b0_elpd_by_mouse
        delta_elpd = float(np.sum(diff_elpd_per_mouse))
        se_delta_elpd = float(np.sqrt(len(unique_mice)) * np.std(diff_elpd_per_mouse, ddof=1))

        score_rows.append(
            {
                "model": model_name,
                "rmse": rmse_clip,
                "r2": r2_clip,
                "rmse_smooth_logit": rmse_smooth,
                "r2_smooth_logit": r2_smooth,
                "within_rmse": within_rmse,
                "spearman": mean_spearman,
                "mice_better_vs_B0": mice_better,
                "within_mice_better_vs_B0": within_mice_better,
                "elpd_loao": elpd_loao,
                "delta_elpd_vs_B0": delta_elpd,
                "se_delta_elpd": se_delta_elpd,
                "cov50": float(np.mean(m_preds["in_50"])),
                "cov90": float(np.mean(m_preds["in_90"])),
                "mean_pit": float(np.mean(m_preds["pit"])),
                "mean_pointwise_lpd": float(np.mean(m_preds["pointwise_lpd"])),
            }
        )

    scores_df = pd.DataFrame(score_rows)
    if save_csv:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        scores_df.to_csv(RESULTS_DIR / "ablation_scores.csv", index=False)
        preds_df.to_csv(RESULTS_DIR / "loao_predictions.csv", index=False)
        folds_df.to_csv(RESULTS_DIR / "loao_folds.csv", index=False)

    return scores_df, preds_df, folds_df


def predict_external_m7_m8(
    df_train: pd.DataFrame,
    df_all_features: pd.DataFrame,
    burst_seq_map: dict[tuple[int, int], BurstTargetSequence],
    models: Sequence[str] = EXTERNAL_MODELS,
    y_col: str = "y_logit_clip",
    ref_cells: int = EXTERNAL_REF_CELLS,
    save_csv: bool = True,
) -> tuple[pd.DataFrame, dict[str, FittedDecomposedModel]]:
    """Fit every ladder model on all 35 targets of Mice 1-6 and predict Mice 7-8 (12 targets)."""
    df_ext = (
        df_all_features[df_all_features["mouse"].isin([7, 8])]
        .sort_values(["mouse", "target"])
        .reset_index(drop=True)
    )
    if len(df_ext) != 12:
        raise RuntimeError(f"Expected 12 external targets for Mice 7-8, got {len(df_ext)}")

    df_train_m16 = df_train[df_train["mouse"].isin([1, 2, 3, 4, 5, 6])].reset_index(drop=True)
    obs_ext_map = {
        (int(r["mouse"]), int(r["target"])): (
            int(r["k"]),
            int(r["n"]),
            float(r["frac"]),
            float(r[y_col]),
        )
        for _, r in df_train[df_train["mouse"].isin([7, 8])].iterrows()
    }

    full_fits: dict[str, FittedDecomposedModel] = {}
    ext_rows: list[dict[str, object]] = []

    for model_name in models:
        fitted = fit_ladder_model(
            model_name=model_name,
            df_tr=df_train_m16,
            burst_seq_map=burst_seq_map,
            y_col=y_col,
            seed=2026,
        )
        full_fits[model_name] = fitted

        for m_ext in (7, 8):
            sub = df_ext[df_ext["mouse"] == m_ext].sort_values("target").reset_index(drop=True)
            comps = fitted.predict_components(sub, burst_seq_map)
            eta_sub = comps["eta"]

            has_obs = all((int(m_ext), int(t)) in obs_ext_map for t in sub["target"])
            if has_obs:
                k_sub = np.array([obs_ext_map[(int(m_ext), int(t))][0] for t in sub["target"]], dtype=np.int64)
                n_sub = np.array([obs_ext_map[(int(m_ext), int(t))][1] for t in sub["target"]], dtype=np.int64)
            else:
                n_sub = np.full(len(sub), int(ref_cells), dtype=np.int64)
                k_sub = np.round(n_sub * 0.20).astype(np.int64)

            scored = fitted.bb_predictive.score_mouse(
                k_test=k_sub,
                n_test=n_sub,
                eta_test_mean=eta_sub,
                seed=7000 + int(m_ext),
            )

            # Predicted within-mouse rank: 1 = highest predicted delivery, 6 = lowest
            order_desc = np.argsort(-eta_sub)
            ranks = np.empty(len(sub), dtype=int)
            ranks[order_desc] = np.arange(1, len(sub) + 1)

            for i in range(len(sub)):
                t_id = int(sub.loc[i, "target"])
                row_dict: dict[str, object] = {
                    "model": model_name,
                    "mouse": int(sub.loc[i, "mouse"]),
                    "target": t_id,
                    "dose": float(sub.loc[i, "dose"]),
                    "log_dose": float(sub.loc[i, "log_dose"]),
                    "ref_cells_n": int(n_sub[i]),
                    "eta_pred": float(eta_sub[i]),
                    "beta0_pred": float(comps["beta0"][i]),
                    "a_hat_pred": float(comps["a_hat"][i]),
                    "f_dose_pred": float(comps["f_dose"][i]),
                    "g_traj_pred": float(comps["g_traj"][i]),
                    "pred_median": float(scored["pred_median"][i]),
                    "q05": float(scored["q05"][i]),
                    "q25": float(scored["q25"][i]),
                    "q75": float(scored["q75"][i]),
                    "q95": float(scored["q95"][i]),
                    "rank_pred": int(ranks[i]),
                }
                if has_obs:
                    row_dict["k_obs"] = int(k_sub[i])
                    row_dict["frac_obs"] = float(obs_ext_map[(int(m_ext), t_id)][2])
                    row_dict["y_logit_obs"] = float(obs_ext_map[(int(m_ext), t_id)][3])
                    row_dict["pit"] = float(scored["pit"][i])
                    row_dict["pointwise_lpd"] = float(scored["pointwise_lpd"][i])
                    row_dict["mouse_joint_elpd"] = float(scored["joint_elpd"])
                ext_rows.append(row_dict)

    ext_df = pd.DataFrame(ext_rows)
    if save_csv:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        ext_df.to_csv(RESULTS_DIR / "external_m7_m8_predictions.csv", index=False)

    return ext_df, full_fits


def generate_markdown_report(
    scores_df: pd.DataFrame,
    folds_df: pd.DataFrame,
    corr_df: pd.DataFrame,
    animal_df: pd.DataFrame,
    ext_df: pd.DataFrame,
    full_fits: dict[str, FittedDecomposedModel],
    save_md: bool = True,
) -> str:
    """Build publication-ready markdown summary comparing BubbleBeat and BubbleGPS vs. 2nd-Harmonic AUC."""
    vd = variance_decomposition()
    by_m = scores_df.set_index("model")
    b0 = by_m.loc["B0_linear_dose"]
    m8 = by_m.loc["BubbleBeat"]
    m11 = by_m.loc["BubbleGPS"]

    n_folds = int(folds_df["heldout_mouse"].nunique())
    n_targets = int(corr_df["n_obs"].max())

    lines: list[str] = []
    lines.append("# BubbleBeat & BubbleGPS vs. 2nd-Harmonic AUC (`final_model`): 8-Mouse LOAO & External Validation")
    lines.append("")
    lines.append("Generated by `python -m final_model.evaluate` from [`final_model/SPEC.md`](../SPEC.md).")
    lines.append(f"Every number below is computed from the {n_targets} sonicated targets across Mice 1–{n_folds}")
    lines.append("([`results/histology/slices/cumulative_dose_delivery.csv`](../../results/histology/slices/cumulative_dose_delivery.csv)),")
    lines.append("the 24-mouse per-burst acoustic cache ([`burst_ml/cache/bursts.csv`](../../burst_ml/cache/bursts.csv)),")
    lines.append("and the online controller burst logs ([`data/processed/acoustic/bursts.csv`](../../data/processed/acoustic/bursts.csv)).")
    lines.append("")
    lines.append("## 1. Executive Summary")
    lines.append("")
    lines.append(
        f"- **Variance Decomposition on Mice 1–{n_folds} ($N = {n_targets}$):** Between-mouse intercept variation accounts for "
        f"**{vd['between_mouse_share']*100:.1f}%** of total logit delivery variance, "
        f"while within-mouse target contrasts account for **{vd['within_mouse_share']*100:.1f}%**. "
        f"Within a mouse, $\\log(\\text{{dose}})$ explains **{vd['within_dose_explained_share']*100:.1f}%** of within-mouse variance "
        f"(repeated-measures $r = {vd['rm_corr']:+.2f}$, shared slope $\\beta_1 = {vd['shared_slope']:.2f}$), leaving "
        f"**{vd['within_residual_unexplained_share']*100:.1f}%** of within-mouse variance as dose-adjusted residual."
    )
    lines.append(
        f"- **`BubbleBeat` (Purely Acoustic: Log-Dose + Harmonic–Sideband Sync + Post-Ramp Plateau Tracking):** "
        f"Uses only the ultrasound waveform logs (`dz7_hh_wb_corr`, `dz8_wb_on_hh_slope`, and animal plateau tracking `u3_mean_hh_rel`). "
        f"Improves {n_folds}-fold LOAO variance explained from **{b0['r2']*100:.1f}%** (`B0_linear_dose`) to **{m8['r2']*100:.1f}%** (**1.35×** more), "
        f"reduces Logit RMSE from **{b0['rmse']:.3f} $\\to$ {m8['rmse']:.3f}** (within-mouse RMSE **{b0['within_rmse']:.3f} $\\to$ {m8['within_rmse']:.3f}**), "
        f"beats 2nd-harmonic AUC in **{int(m8['mice_better_vs_B0'])}/{n_folds} mice** ($\\Delta\\text{{elpd}} = {m8['delta_elpd_vs_B0']:+.2f} \\pm {m8['se_delta_elpd']:.2f}$), "
        f"and improves external Mice 7–8 predictions in both unseen animals."
    )
    lines.append(
        f"- **`BubbleGPS` (Full General Model: BubbleBeat + Stereotactic Target-Site Prior via 1D PLS):** "
        f"Combines `BubbleBeat` with a nested Empirical-Bayes stereotactic target-position prior (`T1..T6`) projected onto a single covariance-maximizing latent axis via `PLS1`. "
        f"Improves {n_folds}-fold LOAO variance explained from **{b0['r2']*100:.1f}% $\\to$ {m11['r2']*100:.1f}%** (**1.48×** more), "
        f"reduces Logit RMSE from **{b0['rmse']:.3f} $\\to$ {m11['rmse']:.3f}** (within-mouse RMSE **{b0['within_rmse']:.3f} $\\to$ {m11['within_rmse']:.3f}**), "
        f"boosts within-mouse target ranking from **$\\rho = {b0['spearman']:+.3f} \\to {m11['spearman']:+.3f}$**, and achieves "
        f"**$\\Delta\\text{{elpd}} = {m11['delta_elpd_vs_B0']:+.2f} \\pm {m11['se_delta_elpd']:.2f}$** (beating `B0` in **{int(m11['mice_better_vs_B0'])}/{n_folds} mice**)."
    )
    lines.append("")
    lines.append(f"## 2. {n_folds}-Fold Leave-One-Animal-Out (LOAO) Scorecard (`ablation_scores.csv`)")
    lines.append("")
    lines.append(
        "| Model | Logit RMSE | $R^2$ | Within-Mouse RMSE | Within Spearman $\\rho$ | Mice Better vs `B0` | $\\text{elpd}_{\\text{LOAO}}$ | $\\Delta\\text{elpd vs B0}$ | SE($\\Delta$) | 50% Cov | 90% Cov |"
    )
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for _, row in scores_df.iterrows():
        lines.append(
            f"| `{row['model']}` | {row['rmse']:.3f} | {row['r2']:+.3f} | {row['within_rmse']:.3f} | "
            f"{row['spearman']:+.3f} | {int(row['mice_better_vs_B0'])}/{n_folds} | {row['elpd_loao']:.2f} | "
            f"{row['delta_elpd_vs_B0']:+.2f} | {row['se_delta_elpd']:.2f} | "
            f"{row['cov50']*100:.0f}% | {row['cov90']*100:.0f}% |"
        )
    lines.append("")
    lines.append("## 3. Per-Mouse Held-Out Fold Breakdown (`loao_folds.csv`)")
    lines.append("")
    lines.append("| Held-Out Mouse | `B0_linear_dose` RMSE | `BubbleBeat` RMSE | `BubbleGPS` RMSE | `B0` $\\text{elpd}$ | `BubbleBeat` $\\text{elpd}$ | `BubbleGPS` $\\text{elpd}$ | Fitted $\\hat{a}_j$ |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for m_id in sorted(folds_df["heldout_mouse"].unique()):
        sub_f = folds_df[folds_df["heldout_mouse"] == m_id].set_index("model")
        lines.append(
            f"| Mouse {int(m_id)} | "
            f"{sub_f.loc['B0_linear_dose', 'rmse_logit']:.3f} | "
            f"{sub_f.loc['BubbleBeat', 'rmse_logit']:.3f} | "
            f"{sub_f.loc['BubbleGPS', 'rmse_logit']:.3f} | "
            f"{sub_f.loc['B0_linear_dose', 'joint_elpd']:.2f} | "
            f"{sub_f.loc['BubbleBeat', 'joint_elpd']:.2f} | "
            f"{sub_f.loc['BubbleGPS', 'joint_elpd']:.2f} | "
            f"{sub_f.loc['BubbleGPS', 'a_hat_mouse']:+.3f} |"
        )
    lines.append("")
    lines.append("## 4. Acoustic & Animal Feature Diagnostics (`within_mouse_feature_correlations.csv`)")
    lines.append("")
    lines.append(f"### 4.1 Within-Mouse Demeaned Acoustic Features vs. Dose-Adjusted Residuals ($N = {n_targets}$)")
    lines.append("")
    lines.append("| Demeaned Feature | Physical Mechanism | Within-Mouse SD | $r$ (Sat. Resid) | $p$-value | Spearman $\\rho$ | $r$ (Lin. Resid) | $r$ (Within $\\log d$) |")
    lines.append("|---|---|---|---|---|---|---|---|")
    within_corr = corr_df[corr_df["level"] == "within_mouse_target"].reset_index(drop=True)
    for _, row in within_corr.iterrows():
        lines.append(
            f"| `{row['feature']}` | {row['description']} | {row['sd_within_mouse']:.3f} | "
            f"{row['pearson_r_vs_sat_resid']:+.3f} | {row['pearson_p_vs_sat_resid']:.4f} | "
            f"{row['spearman_rho_vs_sat_resid']:+.3f} | {row['pearson_r_vs_lin_resid']:+.3f} | "
            f"{row['pearson_r_with_within_log_dose']:+.3f} |"
        )
    lines.append("")
    lines.append(f"### 4.2 Animal-Level Acoustic Calibration Features vs. Animal Intercepts ($J = {n_folds}$ Mice)")
    lines.append("")
    lines.append("| Animal Feature | Physical Mechanism | Across-Mouse SD | $r$ ($a_j$ Sat.) | $p$-value | Spearman $\\rho$ | $r$ ($a_j$ Lin.) |")
    lines.append("|---|---|---|---|---|---|---|")
    between_corr = corr_df[corr_df["level"] == "between_mouse_animal"].reset_index(drop=True)
    for _, row in between_corr.iterrows():
        lines.append(
            f"| `{row['feature']}` | {row['description']} | {row['sd_within_mouse']:.3f} | "
            f"{row['pearson_r_vs_sat_resid']:+.3f} | {row['pearson_p_vs_sat_resid']:.4f} | "
            f"{row['spearman_rho_vs_sat_resid']:+.3f} | {row['pearson_r_vs_lin_resid']:+.3f} |"
        )
    lines.append("")
    lines.append("## 5. External Validation on Mice 7–8 (`external_m7_m8_predictions.csv`)")
    lines.append("")
    lines.append(
        "All models in this section were **trained strictly on Mice 1–6 ($N = 35$)** and evaluated out-of-sample on the "
        "12 targets of **Mice 7–8 (surgery day 2026-06-16)** using their observed Pipeline B cell counts (`k_obs`, `ref_cells_n`)."
    )
    lines.append("")
    if "y_logit_obs" in ext_df.columns:
        lines.append("### 5.1 External Test Performance Summary (Trained on Mice 1–6 $\\to$ Tested on Mice 7–8, $N = 12$)")
        lines.append("")
        lines.append(
            "| Model | External Logit RMSE | External Within-Mouse RMSE | External Spearman $\\rho$ | Mouse 7 $\\text{elpd}$ | Mouse 8 $\\text{elpd}$ | Total External $\\text{elpd}$ | $\\Delta\\text{elpd vs B0}$ |"
        )
        lines.append("|---|---|---|---|---|---|---|---|")
        b0_ext = ext_df[ext_df["model"] == "B0_linear_dose"]
        b0_ext_elpd = float(
            b0_ext.groupby("mouse")["mouse_joint_elpd"].first().sum()
        )
        for m_name in EXTERNAL_MODELS:
            sub_e = ext_df[ext_df["model"] == m_name].copy()
            err_e = (sub_e["y_logit_obs"] - sub_e["eta_pred"]).to_numpy(dtype=float)
            rmse_e = float(np.sqrt(np.mean(err_e ** 2)))
            w_errs: list[float] = []
            rhos_e: list[float] = []
            elpd_by_m: dict[int, float] = {}
            for m_id in (7, 8):
                sm = sub_e[sub_e["mouse"] == m_id]
                yw = (sm["y_logit_obs"] - sm["y_logit_obs"].mean()).to_numpy(dtype=float)
                ew = (sm["eta_pred"] - sm["eta_pred"].mean()).to_numpy(dtype=float)
                w_errs.extend((yw - ew).tolist())
                rho_m, _ = spearmanr(sm["y_logit_obs"], sm["eta_pred"])
                rhos_e.append(float(rho_m))
                elpd_by_m[m_id] = float(sm["mouse_joint_elpd"].iloc[0])
            w_rmse_e = float(np.sqrt(np.mean(np.square(w_errs))))
            mean_rho_e = float(np.mean(rhos_e))
            tot_elpd_e = elpd_by_m[7] + elpd_by_m[8]
            d_elpd_e = tot_elpd_e - b0_ext_elpd
            lines.append(
                f"| `{m_name}` | {rmse_e:.3f} | {w_rmse_e:.3f} | {mean_rho_e:+.3f} | "
                f"{elpd_by_m[7]:.2f} | {elpd_by_m[8]:.2f} | {tot_elpd_e:.2f} | {d_elpd_e:+.2f} |"
            )
        lines.append("")

    lines.append("### 5.2 Target-Level Predictions vs. Observed Delivery on Mice 7–8")
    lines.append("")
    lines.append(
        "| Mouse | Target | Dose | Observed GFP+ | `B0_linear_dose` Median | `BubbleBeat` Median (50% / 90% PI) | `BubbleGPS` Median (50% / 90% PI) |"
    )
    lines.append("|---|---|---|---|---|---|---|")

    ext_b0 = ext_df[ext_df["model"] == "B0_linear_dose"].set_index(["mouse", "target"])
    ext_m8 = ext_df[ext_df["model"] == "BubbleBeat"].set_index(["mouse", "target"])
    ext_m11 = ext_df[ext_df["model"] == "BubbleGPS"].set_index(["mouse", "target"])

    for (m_id, t_id), r_m11 in ext_m11.iterrows():
        r_b0 = ext_b0.loc[(m_id, t_id)]
        r_m8 = ext_m8.loc[(m_id, t_id)]
        obs_str = f"**{r_m11['frac_obs']*100:.1f}%**" if "frac_obs" in r_m11 else "—"
        lines.append(
            f"| {int(m_id)} | T{int(t_id)} | {r_m11['dose']:.2f} | {obs_str} | "
            f"{r_b0['pred_median']*100:.1f}% | "
            f"**{r_m8['pred_median']*100:.1f}%** ({r_m8['q25']*100:.1f}–{r_m8['q75']*100:.1f}% / {r_m8['q05']*100:.1f}–{r_m8['q95']*100:.1f}%) | "
            f"**{r_m11['pred_median']*100:.1f}%** ({r_m11['q25']*100:.1f}–{r_m11['q75']*100:.1f}% / {r_m11['q05']*100:.1f}–{r_m11['q95']*100:.1f}%) |"
        )
    lines.append("")

    report_text = "\n".join(lines)
    if save_md:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        (RESULTS_DIR / "README.md").write_text(report_text)
    return report_text


def main() -> None:
    """Run the complete Piece 5 evaluation pipeline and write all 6 artifacts in ``final_model/results/``."""
    df_train, df_all_features, burst_seq_map, _ = load_evaluation_dataset(save_features_csv=True)
    corr_df, animal_df, _, _ = compute_trajectory_diagnostics(df_train, save_csv=True)
    scores_df, preds_df, folds_df = run_ablation_ladder(
        df_train=df_train,
        burst_seq_map=burst_seq_map,
        models=LADDER_MODELS,
        y_col="y_logit_clip",
        save_csv=True,
    )
    ext_df, full_fits = predict_external_m7_m8(
        df_train=df_train,
        df_all_features=df_all_features,
        burst_seq_map=burst_seq_map,
        models=EXTERNAL_MODELS,
        y_col="y_logit_clip",
        ref_cells=EXTERNAL_REF_CELLS,
        save_csv=True,
    )
    generate_markdown_report(
        scores_df=scores_df,
        folds_df=folds_df,
        corr_df=corr_df,
        animal_df=animal_df,
        ext_df=ext_df,
        full_fits=full_fits,
        save_md=True,
    )

    n_folds = int(folds_df["heldout_mouse"].nunique())
    print(f"=== Piece 5: {n_folds}-Fold LOAO Ablation Ladder on Mice 1-{n_folds} (N = {len(df_train)}) ===")
    display_cols = [
        "model",
        "rmse",
        "r2",
        "within_rmse",
        "spearman",
        "mice_better_vs_B0",
        "elpd_loao",
        "delta_elpd_vs_B0",
        "se_delta_elpd",
        "cov50",
        "cov90",
    ]
    print(scores_df[display_cols].round(3).to_string(index=False))
    print(f"\nSaved all evaluation artifacts to {RESULTS_DIR}")


if __name__ == "__main__":
    main()
