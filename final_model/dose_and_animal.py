"""Piece 3: Stage 1 Monotone Saturating Dose Curve & Stage 2 Animal Baseline.

Implements:
1. ``phi_sat``: Bounded concave log-saturation basis with phi_sat(0) == 0.
2. ``SaturatingDoseCurve`` & ``fit_dose_curve``: Stage 1 fixed-effects saturating
   log-dose fitter with inner leave-one-mouse-out CV over the saturation parameter tau.
3. ``AnimalCalibrationModel`` & ``fit_animal_calibration``: Stage 2 empirical-Bayes /
   Ridge shrinkage predictor for animal-level random intercepts from calibration
   features (u1_ref_log_dose, u2_animal_suscept).
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np


def _softplus(x: np.ndarray | float) -> np.ndarray:
    """Numerically stable log(1 + exp(x))."""
    x_arr = np.asarray(x, dtype=float)
    return np.logaddexp(0.0, x_arr)


def phi_sat(
    ell: np.ndarray | float,
    tau: float,
    ell_c: float = float(np.log(1.5)),
    tau_scale: float = 0.5,
) -> np.ndarray:
    """Bounded concave log-saturation basis anchored at phi_sat(0) = 0.

    Formula:
        phi_tau(ell) = ell - tau * tau_scale * [
            log(1 + exp((ell - ell_c) / tau_scale))
            - log(1 + exp(-ell_c / tau_scale))
        ]

    Properties for tau in [0, 1] and tau_scale > 0:
    - phi_sat(ell, tau=0.0) == ell identically.
    - phi_sat(0.0, tau) == 0.0 identically for all tau.
    - First derivative: 1 - tau * sigmoid((ell - ell_c) / tau_scale) in [1 - tau, 1] > 0.
    - Second derivative: -(tau / tau_scale) * sigmoid * (1 - sigmoid) <= 0 (concave).
    """
    if tau_scale <= 0.0:
        raise ValueError(f"tau_scale must be positive, got {tau_scale}")
    ell_arr = np.asarray(ell, dtype=float)
    tau_f = float(tau)
    if tau_f == 0.0:
        return ell_arr.copy() if ell_arr.ndim > 0 else np.asarray(ell_arr, dtype=float)

    sp_ell = _softplus((ell_arr - ell_c) / tau_scale)
    sp_zero = _softplus(-ell_c / tau_scale)
    return ell_arr - tau_f * tau_scale * (sp_ell - sp_zero)


def _fit_fixed_effects_given_phi(
    phi: np.ndarray,
    y: np.ndarray,
    mouse_ids: np.ndarray,
) -> tuple[float, float, dict[int, float], float, float]:
    """Fit y_{ij} = alpha_j + beta1 * phi_{ij} with beta1 >= 0 via within-mouse demeaning.

    Returns:
        beta0: unweighted mean of mouse intercepts alpha_j across unique mice
        beta1: shared non-negative slope on phi
        mouse_offsets: dict mapping mouse_id -> (alpha_j - beta0), summing to 0
        sigma_resid: residual standard error sqrt(RSS / max(N - J - 1, 1))
        sigma_a: sample SD (ddof=1) of mouse_offsets across the J mice
    """
    phi_arr = np.asarray(phi, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    m_arr = np.asarray(mouse_ids)
    unique_mice = np.unique(m_arr)
    n_mice = len(unique_mice)
    n_obs = len(y_arr)

    phi_centered = np.empty_like(phi_arr)
    y_centered = np.empty_like(y_arr)
    phi_means: dict[int, float] = {}
    y_means: dict[int, float] = {}

    for m in unique_mice:
        mask = m_arr == m
        m_int = int(m)
        pm = float(np.mean(phi_arr[mask]))
        ym = float(np.mean(y_arr[mask]))
        phi_means[m_int] = pm
        y_means[m_int] = ym
        phi_centered[mask] = phi_arr[mask] - pm
        y_centered[mask] = y_arr[mask] - ym

    denom = float(np.dot(phi_centered, phi_centered))
    if denom > 1e-12:
        beta1 = max(0.0, float(np.dot(phi_centered, y_centered) / denom))
    else:
        beta1 = 0.0

    alphas: dict[int, float] = {
        int(m): y_means[int(m)] - beta1 * phi_means[int(m)] for m in unique_mice
    }
    beta0 = float(np.mean(list(alphas.values())))
    mouse_offsets: dict[int, float] = {
        m: alpha_m - beta0 for m, alpha_m in alphas.items()
    }

    y_hat = np.empty_like(y_arr)
    for m in unique_mice:
        mask = m_arr == m
        y_hat[mask] = alphas[int(m)] + beta1 * phi_arr[mask]

    rss = float(np.sum((y_arr - y_hat) ** 2))
    dof = max(n_obs - n_mice - 1, 1)
    sigma_resid = float(np.sqrt(rss / dof))

    if n_mice > 1:
        sigma_a = float(np.std(list(mouse_offsets.values()), ddof=1))
    else:
        sigma_a = 0.0

    return beta0, beta1, mouse_offsets, sigma_resid, sigma_a


@dataclass(frozen=True)
class SaturatingDoseCurve:
    """Stage 1 fitted monotone saturating log-dose response model."""

    beta0: float
    beta1: float
    tau: float
    ell_c: float
    tau_scale: float
    mouse_offsets: dict[int, float]
    sigma_resid: float
    sigma_a: float

    def f_sat(self, ell: np.ndarray | float) -> np.ndarray:
        """Evaluate beta1 * phi_sat(ell; tau, ell_c, tau_scale)."""
        return self.beta1 * phi_sat(
            ell, tau=self.tau, ell_c=self.ell_c, tau_scale=self.tau_scale
        )

    def predict_logit(
        self,
        ell: np.ndarray | float,
        mouse_offset: np.ndarray | float = 0.0,
    ) -> np.ndarray:
        """Predict logit delivery: beta0 + mouse_offset + f_sat(ell)."""
        return self.beta0 + np.asarray(mouse_offset, dtype=float) + self.f_sat(ell)

    def within_mouse_residuals(
        self,
        ell: np.ndarray,
        y: np.ndarray,
        mouse_ids: np.ndarray,
    ) -> np.ndarray:
        """Compute dose-adjusted within-mouse residuals r_{ij}.

        r_{ij} = (y_{ij} - y_bar_j) - (f_sat(ell_{ij}) - f_sat_bar_j)
        Identically sums to 0 within every mouse j.
        """
        ell_arr = np.asarray(ell, dtype=float)
        y_arr = np.asarray(y, dtype=float)
        m_arr = np.asarray(mouse_ids)
        f_vals = self.f_sat(ell_arr)

        residuals = np.empty_like(y_arr)
        for m in np.unique(m_arr):
            mask = m_arr == m
            y_dm = y_arr[mask] - float(np.mean(y_arr[mask]))
            f_dm = f_vals[mask] - float(np.mean(f_vals[mask]))
            residuals[mask] = y_dm - f_dm
        return residuals


def fit_dose_curve(
    ell: np.ndarray,
    y: np.ndarray,
    mouse_ids: np.ndarray,
    saturate: bool = True,
    tau_grid: np.ndarray | None = None,
    ell_c: float = float(np.log(1.5)),
    tau_scale: float = 0.5,
) -> SaturatingDoseCurve:
    """Fit Stage 1 saturating log-dose curve with inner leave-one-mouse-out CV for tau.

    Parameters
    ----------
    ell : np.ndarray
        Log-dose values log(d_{ij}), shape (N,).
    y : np.ndarray
        Smoothed logit delivery targets y_{ij}, shape (N,).
    mouse_ids : np.ndarray
        Integer mouse identifiers for each target, shape (N,).
    saturate : bool, default True
        If False, fixes tau = 0.0 (exact linear log-dose model B0).
        If True, selects tau in tau_grid minimizing inner LOAO 0.5 * total_sse + 0.5 * within_sse.
    tau_grid : np.ndarray | None, optional
        Candidate values of tau in [0, 0.95]. Defaults to np.linspace(0.0, 0.95, 20).
    ell_c : float, default log(1.5)
        Saturation bend threshold in log-dose.
    tau_scale : float, default 0.5
        Softplus transition scale.
    """
    ell_arr = np.asarray(ell, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    m_arr = np.asarray(mouse_ids)
    unique_mice = np.unique(m_arr)

    if not saturate or len(unique_mice) < 2:
        best_tau = 0.0
    else:
        if tau_grid is None:
            candidates = np.linspace(0.0, 0.95, 20)
        else:
            candidates = np.asarray(tau_grid, dtype=float)

        best_tau = 0.0
        best_loss = float("inf")

        for tau_cand in candidates:
            tau_f = float(tau_cand)
            phi_all = phi_sat(ell_arr, tau=tau_f, ell_c=ell_c, tau_scale=tau_scale)
            total_sse = 0.0
            within_sse = 0.0

            for held_m in unique_mice:
                val_mask = m_arr == held_m
                tr_mask = ~val_mask

                beta0_tr, beta1_tr, _, _, _ = _fit_fixed_effects_given_phi(
                    phi_all[tr_mask], y_arr[tr_mask], m_arr[tr_mask]
                )

                f_val = beta1_tr * phi_all[val_mask]
                y_val = y_arr[val_mask]

                pred_total = beta0_tr + f_val
                total_sse += float(np.sum((y_val - pred_total) ** 2))

                y_val_dm = y_val - float(np.mean(y_val))
                f_val_dm = f_val - float(np.mean(f_val))
                within_sse += float(np.sum((y_val_dm - f_val_dm) ** 2))

            loss = 0.5 * total_sse + 0.5 * within_sse
            if loss < best_loss - 1e-12:
                best_loss = loss
                best_tau = tau_f

    phi_best = phi_sat(ell_arr, tau=best_tau, ell_c=ell_c, tau_scale=tau_scale)
    beta0, beta1, mouse_offsets, sigma_resid, sigma_a = _fit_fixed_effects_given_phi(
        phi_best, y_arr, m_arr
    )

    return SaturatingDoseCurve(
        beta0=beta0,
        beta1=beta1,
        tau=best_tau,
        ell_c=float(ell_c),
        tau_scale=float(tau_scale),
        mouse_offsets=mouse_offsets,
        sigma_resid=sigma_resid,
        sigma_a=sigma_a,
    )


def _solve_ridge_animal(
    u_centered: np.ndarray,
    a_offsets: np.ndarray,
    alpha: float,
    active_cols: tuple[int, ...],
) -> np.ndarray:
    """Fit Ridge coefficients gamma on active_cols of u_centered with non-negativity on col 0."""
    n_features = u_centered.shape[1]
    gamma = np.zeros(n_features, dtype=float)
    if not active_cols:
        return gamma

    cols = list(active_cols)
    x_sub = u_centered[:, cols]
    gram = x_sub.T @ x_sub + float(alpha) * np.eye(len(cols), dtype=float)
    rhs = x_sub.T @ a_offsets
    w = np.linalg.solve(gram, rhs)

    # Physical sign constraint: higher reference dose (col 0 = u1_ref_log_dose)
    # should not predict lower animal delivery baseline.
    if 0 in cols:
        idx0 = cols.index(0)
        if w[idx0] < 0.0:
            w[idx0] = 0.0
            remaining = [i for i in range(len(cols)) if i != idx0]
            if remaining:
                x_rem = x_sub[:, remaining]
                gram_rem = x_rem.T @ x_rem + float(alpha) * np.eye(len(remaining), dtype=float)
                w_rem = np.linalg.solve(gram_rem, x_rem.T @ a_offsets)
                for r_i, val in zip(remaining, w_rem):
                    w[r_i] = val

    for col_idx, val in zip(cols, w):
        gamma[col_idx] = float(val)
    return gamma


@dataclass(frozen=True)
class AnimalCalibrationModel:
    """Stage 2 Ridge shrinkage model predicting animal random intercept from u_j."""

    gamma: np.ndarray
    alpha_reg: float
    u_mean: np.ndarray
    sigma_a_resid: float
    active_cols: tuple[int, ...]

    def predict_offset(self, u_new: np.ndarray) -> np.ndarray:
        """Predict animal intercept offset a_hat(u_new) = (u_new - u_mean) @ gamma."""
        u_arr = np.asarray(u_new, dtype=float)
        single = u_arr.ndim == 1
        if single:
            u_arr = u_arr.reshape(1, -1)
        preds = (u_arr - self.u_mean.reshape(1, -1)) @ self.gamma
        return preds[0] if single else preds


def fit_animal_calibration(
    u_animal: np.ndarray,
    a_offsets: np.ndarray,
    alpha_grid: np.ndarray | None = None,
) -> AnimalCalibrationModel:
    """Fit Stage 2 shrinkage animal intercept predictor via inner LOO-CV across training mice.

    Parameters
    ----------
    u_animal : np.ndarray
        Animal calibration features of shape (J, P_u), one row per training mouse.
    a_offsets : np.ndarray
        Observed dose-adjusted animal offsets from Stage 1, shape (J,).
    alpha_grid : np.ndarray | None, optional
        Candidate L2 penalties. Defaults to np.logspace(-0.5, 3.0, 25).
    """
    u_arr = np.asarray(u_animal, dtype=float)
    if u_arr.ndim == 1:
        u_arr = u_arr.reshape(-1, 1)
    a_arr = np.asarray(a_offsets, dtype=float).reshape(-1)

    n_mice, n_features = u_arr.shape
    if len(a_arr) != n_mice:
        raise ValueError(
            f"u_animal has {n_mice} rows but a_offsets has {len(a_arr)} entries"
        )

    u_mean = np.mean(u_arr, axis=0)
    if n_mice < 3:
        sigma_zero = float(np.clip(np.sqrt(np.mean(a_arr ** 2)), 0.25, None))
        return AnimalCalibrationModel(
            gamma=np.zeros(n_features, dtype=float),
            alpha_reg=float("inf"),
            u_mean=u_mean,
            sigma_a_resid=sigma_zero,
            active_cols=(),
        )

    if alpha_grid is None:
        alphas = np.logspace(-0.5, 3.0, 25)
    else:
        alphas = np.asarray(alpha_grid, dtype=float).reshape(-1)

    # If caller passed a specific single alpha (e.g., to test monotonic shrinkage),
    # fit directly with that alpha on all columns.
    if len(alphas) == 1:
        alpha_val = float(alphas[0])
        active_cols = tuple(range(n_features))
        u_centered = u_arr - u_mean.reshape(1, -1)
        gamma = _solve_ridge_animal(u_centered, a_arr, alpha_val, active_cols)

        loo_errors = np.empty(n_mice, dtype=float)
        for idx in range(n_mice):
            tr_mask = np.ones(n_mice, dtype=bool)
            tr_mask[idx] = False
            u_tr_mean = np.mean(u_arr[tr_mask], axis=0)
            a_tr_mean = float(np.mean(a_arr[tr_mask]))
            g_fold = _solve_ridge_animal(
                u_arr[tr_mask] - u_tr_mean.reshape(1, -1),
                a_arr[tr_mask] - a_tr_mean,
                alpha_val,
                active_cols,
            )
            pred_idx = a_tr_mean + float((u_arr[idx] - u_tr_mean) @ g_fold)
            loo_errors[idx] = a_arr[idx] - pred_idx
        sigma_resid = float(np.clip(np.sqrt(np.mean(loo_errors ** 2)), 0.25, None))
        return AnimalCalibrationModel(
            gamma=gamma,
            alpha_reg=alpha_val,
            u_mean=u_mean,
            sigma_a_resid=sigma_resid,
            active_cols=active_cols,
        )

    # Null baseline LOO-CV MSE (predicting mean of remaining training mice's offsets)
    null_errors = np.empty(n_mice, dtype=float)
    for idx in range(n_mice):
        tr_mask = np.ones(n_mice, dtype=bool)
        tr_mask[idx] = False
        null_errors[idx] = a_arr[idx] - float(np.mean(a_arr[tr_mask]))
    null_mse = float(np.mean(null_errors ** 2))

    # Candidate column subsets: u1 alone (col 0) and all columns
    candidate_subsets: list[tuple[int, ...]] = [(0,)]
    if n_features > 1:
        candidate_subsets.append(tuple(range(n_features)))

    best_mse = null_mse
    best_alpha = float("inf")
    best_cols: tuple[int, ...] = ()
    best_loo_errors = null_errors.copy()

    # Enforce heavy shrinkage (alpha >= 1.0) during LOO selection when J <= 6
    min_cv_alpha = 1.0 if n_mice <= 6 else 0.0
    cv_alphas = [float(a) for a in alphas if float(a) >= min_cv_alpha]
    if not cv_alphas:
        cv_alphas = [float(a) for a in alphas]

    for cols in candidate_subsets:
        for alpha_val in cv_alphas:
            loo_errors = np.empty(n_mice, dtype=float)
            for idx in range(n_mice):
                tr_mask = np.ones(n_mice, dtype=bool)
                tr_mask[idx] = False
                u_tr = u_arr[tr_mask]
                a_tr = a_arr[tr_mask]
                u_tr_mean = np.mean(u_tr, axis=0)
                a_tr_mean = float(np.mean(a_tr))

                g_fold = _solve_ridge_animal(
                    u_tr - u_tr_mean.reshape(1, -1),
                    a_tr - a_tr_mean,
                    alpha_val,
                    cols,
                )
                pred_idx = a_tr_mean + float((u_arr[idx] - u_tr_mean) @ g_fold)
                loo_errors[idx] = a_arr[idx] - pred_idx

            mse = float(np.mean(loo_errors ** 2))
            if mse < best_mse - 1e-12:
                best_mse = mse
                best_alpha = alpha_val
                best_cols = cols
                best_loo_errors = loo_errors.copy()

    u_centered = u_arr - u_mean.reshape(1, -1)
    a_centered = a_arr - float(np.mean(a_arr))

    if best_cols:
        gamma = _solve_ridge_animal(u_centered, a_centered, best_alpha, best_cols)
        sigma_resid = float(np.clip(np.sqrt(best_mse), 0.25, None))
    else:
        # Fallback: conservative prior-shrunk weight on u1_ref_log_dose (col 0) if correlation > 0,
        # otherwise exact zero intercept-only fallback.
        fallback_alpha = max(float(np.median(alphas)), 5.0)
        g_try = _solve_ridge_animal(u_centered, a_centered, fallback_alpha, (0,))
        if g_try[0] > 0.0:
            gamma = g_try
            best_alpha = fallback_alpha
            best_cols = (0,)
        else:
            gamma = np.zeros(n_features, dtype=float)
            best_alpha = float("inf")
            best_cols = ()
        sigma_resid = float(np.clip(np.sqrt(np.mean(best_loo_errors ** 2)), 0.25, None))

    return AnimalCalibrationModel(
        gamma=gamma,
        alpha_reg=best_alpha,
        u_mean=u_mean,
        sigma_a_resid=sigma_resid,
        active_cols=best_cols,
    )
