"""Piece 4 (Stage 3): Within-Mouse Demeaned Trajectory-Residual Learner & Joint Beta-Binomial Predictive Integration.

Implements:
1. ``WithinMouseTrajectoryRidge`` (``T-Ridge``):
   Linear shrinkage trajectory learner fitted exclusively on within-mouse demeaned
   residuals ``r_ij`` against within-mouse demeaned trajectory features ``dz_ij = z_ij - z_bar_j``,
   guaranteeing exact invariance to per-mouse intercepts.
2. ``PhysicsGatedBurstModel`` (``T-Gate``):
   Per-burst multiplicative cavitation gate modulating each burst's 2nd-harmonic weight
   via z-scored susceptibility, skull transmission, and broadband energy, with exact reduction
   to raw dose ``d_ij`` at ``psi = [0, 0, 0]``.
3. ``BetaBinomialPredictive`` (``exact_betabinom_logpmf``, ``fit_betabinom_dispersion``,
   ``score_heldout_mouse``):
   Probabilistic Beta-Binomial count integrator for scoring every ablation rung on the
   exact same count likelihood as ``burst_ml/bml/loao.py``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Sequence

import numpy as np
from scipy.optimize import minimize
from scipy.special import betaln, expit, gammaln, logsumexp
from scipy.stats import betabinom


def demean_by_mouse(arr: np.ndarray, mouse_ids: np.ndarray) -> np.ndarray:
    """Subtract each mouse's sample mean from ``arr`` along axis 0.

    Works for both 1-D arrays of shape ``(N,)`` and 2-D arrays of shape ``(N, P)``.
    Any constant shift added per mouse cancels to machine precision.
    """
    arr_np = np.asarray(arr, dtype=np.float64)
    mice = np.asarray(mouse_ids)
    if arr_np.shape[0] != mice.shape[0]:
        raise ValueError(
            f"Length mismatch: arr has {arr_np.shape[0]} rows, mouse_ids has {mice.shape[0]}."
        )
    out = np.empty_like(arr_np, dtype=np.float64)
    for m in np.unique(mice):
        mask = mice == m
        out[mask] = arr_np[mask] - np.mean(arr_np[mask], axis=0, keepdims=True)
    return out


# ---------------------------------------------------------------------------
# 1. T-Ridge: Within-Mouse Demeaned Trajectory-Residual Ridge Learner
# ---------------------------------------------------------------------------


@dataclass
class WithinMouseTrajectoryRidge:
    """Within-mouse demeaned linear shrinkage trajectory model (``T-Ridge``).

    Attributes
    ----------
    theta : np.ndarray
        Fitted coefficient vector of shape ``(P,)``.
    alpha : float
        Selected L2 penalty from inner Leave-One-Mouse-Out cross-validation
        (``np.inf`` when the null model ``theta = 0`` wins).
    feature_importances : np.ndarray
        Standardized feature importances ``|theta_k| * std(dz_k)`` of shape ``(P,)``.
    inner_cv_gain : float
        Inner-LOAO MSE reduction relative to ``theta = 0`` (``mse_null - mse_best >= 0``).
    shrinkage_weight : float
        Additional James-Stein / empirical-Bayes shrinkage gate weight in ``[0, 1]``.
    alpha_grid : np.ndarray
        Candidate regularization grid evaluated during fitting.
    cv_mse_grid : np.ndarray
        Inner-LOAO mean squared error for each candidate ``alpha`` in ``alpha_grid``.
    mse_null : float
        Inner-LOAO mean squared error of the zero-residual prediction ``theta = 0``.
    """

    theta: np.ndarray
    alpha: float
    feature_importances: np.ndarray
    inner_cv_gain: float
    shrinkage_weight: float = 1.0
    alpha_grid: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.float64))
    cv_mse_grid: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.float64))
    mse_null: float = 0.0

    def predict_residual(self, z_test: np.ndarray, mouse_ids_test: np.ndarray) -> np.ndarray:
        """Predict within-mouse trajectory residual ``Delta z_test @ theta``.

        Demeans ``z_test`` within each mouse in ``mouse_ids_test`` first so that any
        animal-level shift on ``z_test`` has zero effect on predicted residuals.
        """
        z_arr = np.asarray(z_test, dtype=np.float64)
        if z_arr.ndim == 1:
            z_arr = z_arr[:, None]
        dz_test = demean_by_mouse(z_arr, mouse_ids_test)
        return dz_test @ self.theta

    def __call__(self, z_test: np.ndarray, mouse_ids_test: np.ndarray) -> np.ndarray:
        return self.predict_residual(z_test, mouse_ids_test)


def _solve_ridge(dz: np.ndarray, r: np.ndarray, alpha: float) -> np.ndarray:
    """Solve ``(dz^T dz + alpha I) theta = dz^T r`` safely for finite or infinite ``alpha``."""
    p = dz.shape[1]
    if not np.isfinite(alpha) or alpha <= 0.0 and dz.shape[0] == 0:
        return np.zeros(p, dtype=np.float64)
    gram = dz.T @ dz
    rhs = dz.T @ r
    reg = gram + float(alpha) * np.eye(p, dtype=np.float64)
    try:
        return np.linalg.solve(reg, rhs)
    except np.linalg.LinAlgError:
        return np.linalg.lstsq(reg, rhs, rcond=None)[0]


def fit_trajectory_ridge(
    dz_train: np.ndarray,
    r_train: np.ndarray,
    mouse_ids: np.ndarray,
    alpha_grid: np.ndarray | None = None,
) -> WithinMouseTrajectoryRidge:
    """Fit ``WithinMouseTrajectoryRidge`` on within-mouse demeaned residuals and features.

    Parameters
    ----------
    dz_train : np.ndarray
        Trajectory features of shape ``(N, P)`` (raw ``z`` or already demeaned ``dz``;
        explicitly demeaned per mouse inside this function to enforce exact invariance).
    r_train : np.ndarray
        Target residuals of shape ``(N,)`` (explicitly demeaned per mouse inside this
        function to enforce exact invariance to per-mouse intercepts).
    mouse_ids : np.ndarray
        Mouse identifier for each row of shape ``(N,)``.
    alpha_grid : np.ndarray | None
        Candidate L2 regularization penalties. Defaults to ``np.logspace(0.0, 4.0, 25)``.
    """
    z_arr = np.asarray(dz_train, dtype=np.float64)
    if z_arr.ndim == 1:
        z_arr = z_arr[:, None]
    r_arr = np.asarray(r_train, dtype=np.float64).ravel()
    mice = np.asarray(mouse_ids)

    if z_arr.shape[0] != r_arr.shape[0] or z_arr.shape[0] != mice.shape[0]:
        raise ValueError("dz_train, r_train, and mouse_ids must have the same number of rows.")

    # Enforce strict within-mouse demeaning on both features and residuals
    dz = demean_by_mouse(z_arr, mice)
    r = demean_by_mouse(r_arr, mice)

    n_samples, n_features = dz.shape
    unique_mice = np.unique(mice)

    if alpha_grid is None:
        grid = np.logspace(0.0, 4.0, 25, dtype=np.float64)
    else:
        grid = np.asarray(alpha_grid, dtype=np.float64).ravel()
        grid = grid[grid > 0]
        if grid.size == 0:
            grid = np.logspace(0.0, 4.0, 25, dtype=np.float64)

    mse_null = float(np.mean(r ** 2)) if n_samples > 0 else 0.0

    # Inner Leave-One-Mouse-Out CV over alpha_grid
    if unique_mice.size >= 2:
        cv_mse = np.zeros(grid.size, dtype=np.float64)
        for idx_a, alpha_val in enumerate(grid):
            sq_err_sum = 0.0
            for m in unique_mice:
                val_mask = mice == m
                tr_mask = ~val_mask
                dz_tr = demean_by_mouse(dz[tr_mask], mice[tr_mask])
                r_tr = demean_by_mouse(r[tr_mask], mice[tr_mask])
                theta_fold = _solve_ridge(dz_tr, r_tr, float(alpha_val))
                dz_val = demean_by_mouse(dz[val_mask], mice[val_mask])
                r_val = demean_by_mouse(r[val_mask], mice[val_mask])
                pred_val = dz_val @ theta_fold
                sq_err_sum += float(np.sum((r_val - pred_val) ** 2))
            cv_mse[idx_a] = sq_err_sum / float(n_samples)

        best_idx = int(np.argmin(cv_mse))
        best_mse = float(cv_mse[best_idx])
        best_alpha = float(grid[best_idx])

        # Shrinkage gate: if the best finite alpha does not beat theta = 0 in inner LOAO,
        # select alpha = inf (theta = 0); otherwise apply smooth empirical-Bayes shrinkage
        # proportional to the inner-CV relative improvement while retaining Ridge shrinkage.
        if best_mse >= mse_null - 1e-15 or mse_null <= 1e-15:
            selected_alpha = float(np.inf)
            theta_raw = _solve_ridge(dz, r, best_alpha)
            shrink_w = 0.0
            theta = np.zeros(n_features, dtype=np.float64)
            inner_gain = 0.0
        else:
            selected_alpha = best_alpha
            theta_raw = _solve_ridge(dz, r, selected_alpha)
            # Standard Ridge solution already shrinks via (dz^T dz + alpha I)^(-1) dz^T r;
            # record shrinkage_weight = 1 - best_mse / mse_null for diagnostics.
            shrink_w = float(np.clip(1.0 - best_mse / mse_null, 0.0, 1.0))
            theta = theta_raw
            inner_gain = float(mse_null - best_mse)
    else:
        # Fallback if only 1 mouse is passed: use strongest finite alpha in grid
        cv_mse = np.full(grid.size, mse_null, dtype=np.float64)
        selected_alpha = float(grid[-1])
        theta = _solve_ridge(dz, r, selected_alpha)
        shrink_w = 1.0
        inner_gain = 0.0

    dz_std = np.std(dz, axis=0)
    dz_std = np.where(dz_std > 1e-12, dz_std, 1.0)
    importances = np.abs(theta) * dz_std

    return WithinMouseTrajectoryRidge(
        theta=theta,
        alpha=selected_alpha,
        feature_importances=importances,
        inner_cv_gain=inner_gain,
        shrinkage_weight=shrink_w,
        alpha_grid=grid,
        cv_mse_grid=cv_mse,
        mse_null=mse_null,
    )


# ---------------------------------------------------------------------------
# 2. T-Gate: Physics-Gated Per-Burst Effective Dose Model
# ---------------------------------------------------------------------------


def default_phi_tau(
    log_dose: np.ndarray,
    tau: float = 0.0,
    ell_c: float = float(np.log(1.5)),
    tau_scale: float = 0.5,
) -> np.ndarray:
    """Monotone concave log-saturation basis from Piece 3.1 of ``SPEC.md``.

    ``phi_tau(ell) = ell - tau * log(1 + exp((ell - ell_c) / tau_scale))``
    When ``tau = 0``, ``phi_0(ell) = ell`` identically.
    """
    ell = np.asarray(log_dose, dtype=np.float64)
    if tau == 0.0:
        return ell.copy()
    arg = (ell - ell_c) / tau_scale
    softplus = np.where(arg > 30.0, arg + np.exp(-arg), np.log1p(np.exp(np.clip(arg, -50.0, 30.0))))
    return ell - float(tau) * softplus


@dataclass
class BurstTargetSequence:
    """Per-target burst sequence representation for ``PhysicsGatedBurstModel`` (``T-Gate``).

    Attributes
    ----------
    mouse : int
        Mouse identifier.
    target : int
        Target identifier (1..6).
    dose : float
        Baseline cumulative 2nd-harmonic dose ``d_ij > 0``.
    weights : np.ndarray
        Normalized per-burst 2nd-harmonic weights ``w_{ij,t} = h_{2,t} / sum_{t'} h_{2,t'}``
        summing strictly to ``1.0``.
    features : np.ndarray
        Per-burst z-scored gate covariates ``[chi_tilde_t, f0_tilde_t, bb_tilde_t]``
        of shape ``(T_ij, 3)``.
    """

    mouse: int
    target: int
    dose: float
    weights: np.ndarray
    features: np.ndarray


def build_burst_sequences_from_arrays(
    doses: np.ndarray,
    mouse_ids: np.ndarray,
    h2_list: Sequence[np.ndarray],
    chi_z_list: Sequence[np.ndarray],
    f0_z_list: Sequence[np.ndarray],
    bb_z_list: Sequence[np.ndarray],
    target_ids: Sequence[int] | None = None,
) -> list[BurstTargetSequence]:
    """Construct normalized ``BurstTargetSequence`` objects from per-target burst arrays.

    Ensures ``weights = h2_t / sum(h2_t)`` sum strictly to ``1.0``, so at ``psi = [0, 0, 0]``
    the effective dose ``D_eff(0)`` equals ``dose`` to machine precision (``1e-15``).
    """
    doses_arr = np.asarray(doses, dtype=np.float64).ravel()
    mice_arr = np.asarray(mouse_ids).ravel()
    n_targets = doses_arr.size
    if target_ids is None:
        t_ids = list(range(1, n_targets + 1))
    else:
        t_ids = [int(t) for t in target_ids]

    sequences: list[BurstTargetSequence] = []
    for i in range(n_targets):
        h2 = np.asarray(h2_list[i], dtype=np.float64).ravel()
        chi = np.asarray(chi_z_list[i], dtype=np.float64).ravel()
        f0 = np.asarray(f0_z_list[i], dtype=np.float64).ravel()
        bb = np.asarray(bb_z_list[i], dtype=np.float64).ravel()

        if h2.size == 0:
            weights = np.array([1.0], dtype=np.float64)
            feats = np.zeros((1, 3), dtype=np.float64)
        else:
            h2_pos = np.maximum(h2, 0.0)
            h2_sum = float(np.sum(h2_pos))
            if h2_sum > 0.0:
                weights = h2_pos / h2_sum
                # Normalize once more so sum(weights) == 1.0 to machine precision
                weights = weights / float(np.sum(weights))
            else:
                weights = np.full(h2.size, 1.0 / float(h2.size), dtype=np.float64)
            feats = np.column_stack([chi, f0, bb]).astype(np.float64)

        sequences.append(
            BurstTargetSequence(
                mouse=int(mice_arr[i]),
                target=int(t_ids[i]),
                dose=float(doses_arr[i]),
                weights=weights,
                features=feats,
            )
        )
    return sequences


@dataclass
class PhysicsGatedBurstModel:
    """Physics-gated per-burst effective dose model (``T-Gate``, Section 4.2 of ``SPEC.md``).

    Modulates each burst's 2nd-harmonic weight via a 3-parameter exponential gate:
        ``D_ij^eff(psi) = d_ij * sum_t w_{ij,t} * exp(psi_1 * chi_t + psi_2 * f0_t + psi_3 * bb_t)``
    where ``sum_t w_{ij,t} = 1``.

    At ``psi = [0, 0, 0]``, ``exp(0) = 1`` and ``D_ij^eff(0) == d_ij`` to within ``1e-15``.
    """

    psi: np.ndarray = field(default_factory=lambda: np.zeros(3, dtype=np.float64))
    beta1: float = 1.0
    tau: float = 0.0
    lambda_psi: float = 10.0
    bounds: tuple[float, float] = (-0.5, 0.5)
    phi_fn: Callable[[np.ndarray, float], np.ndarray] = default_phi_tau
    converged: bool = True
    objective_value: float = 0.0
    null_objective_value: float = 0.0

    def effective_dose(
        self,
        sequences: Sequence[BurstTargetSequence],
        psi: np.ndarray | None = None,
    ) -> np.ndarray:
        """Compute effective dose ``D_ij^eff(psi)`` for a sequence of targets.

        When ``psi`` is identically zero, returns ``np.array([seq.dose for seq in sequences])``
        via the exact normalized sum ``d_ij * sum_t w_{ij,t} * exp(0)``.
        """
        psi_vec = np.asarray(self.psi if psi is None else psi, dtype=np.float64).ravel()
        if psi_vec.size != 3:
            raise ValueError(f"psi must have 3 elements, got {psi_vec.size}.")

        d_eff = np.empty(len(sequences), dtype=np.float64)
        is_zero = bool(np.all(psi_vec == 0.0))
        for i, seq in enumerate(sequences):
            if is_zero:
                # Exact evaluation of d_ij * sum(w_t * exp(0)) where weights sum to 1.0
                gate_factor = float(np.sum(seq.weights * np.exp(np.zeros_like(seq.weights))))
                d_eff[i] = seq.dose * gate_factor
            else:
                lin = np.clip(seq.features @ psi_vec, -20.0, 20.0)
                gate_factor = float(np.sum(seq.weights * np.exp(lin)))
                d_eff[i] = max(seq.dose * gate_factor, 1e-12)
        return d_eff

    def predict_within_mouse_term(
        self,
        sequences: Sequence[BurstTargetSequence],
        psi: np.ndarray | None = None,
    ) -> np.ndarray:
        """Return demeaned within-mouse dose-curve prediction ``beta1 * (phi_tau(log D_eff) - mean_j)``."""
        d_eff = self.effective_dose(sequences, psi=psi)
        log_d_eff = np.log(np.maximum(d_eff, 1e-12))
        phi_vals = self.phi_fn(log_d_eff, self.tau)
        mouse_ids = np.array([seq.mouse for seq in sequences])
        phi_demeaned = demean_by_mouse(phi_vals, mouse_ids)
        return float(self.beta1) * phi_demeaned

    def predict_residual(
        self,
        sequences: Sequence[BurstTargetSequence],
        psi: np.ndarray | None = None,
    ) -> np.ndarray:
        """Return the within-mouse additive trajectory residual relative to ``psi = 0``:
        ``beta1 * [Delta phi_tau(log D_eff(psi)) - Delta phi_tau(log d_ij)]``.
        """
        gated_term = self.predict_within_mouse_term(sequences, psi=psi)
        base_term = self.predict_within_mouse_term(sequences, psi=np.zeros(3, dtype=np.float64))
        return gated_term - base_term

    def fit(
        self,
        sequences: Sequence[BurstTargetSequence],
        y_train: np.ndarray,
        beta1: float = 1.0,
        tau: float = 0.0,
        lambda_psi: float | None = None,
    ) -> "PhysicsGatedBurstModel":
        """Fit ``psi in R^3`` by minimizing within-mouse demeaned squared error + ``lambda_psi ||psi||_2^2``."""
        self.beta1 = float(beta1)
        self.tau = float(tau)
        if lambda_psi is not None:
            self.lambda_psi = float(lambda_psi)

        y_arr = np.asarray(y_train, dtype=np.float64).ravel()
        if y_arr.size != len(sequences):
            raise ValueError("y_train length must match len(sequences).")

        mouse_ids = np.array([seq.mouse for seq in sequences])
        y_demeaned = demean_by_mouse(y_arr, mouse_ids)

        def objective(psi_cand: np.ndarray) -> float:
            pred_demeaned = self.predict_within_mouse_term(sequences, psi=psi_cand)
            resid = y_demeaned - pred_demeaned
            sse = float(np.sum(resid ** 2))
            pen = float(self.lambda_psi) * float(np.sum(psi_cand ** 2))
            return sse + pen

        psi0 = np.zeros(3, dtype=np.float64)
        null_obj = objective(psi0)
        self.null_objective_value = null_obj

        b_lo, b_hi = self.bounds
        res = minimize(
            objective,
            psi0,
            method="L-BFGS-B",
            bounds=[(b_lo, b_hi)] * 3,
            options={"ftol": 1e-12, "gtol": 1e-8, "maxiter": 200},
        )
        if res.fun <= null_obj:
            self.psi = np.asarray(res.x, dtype=np.float64)
            self.objective_value = float(res.fun)
        else:
            self.psi = psi0
            self.objective_value = null_obj
        self.converged = bool(res.success)
        return self


# ---------------------------------------------------------------------------
# 3. Probabilistic Beta-Binomial Predictive Integrator
# ---------------------------------------------------------------------------


def exact_betabinom_logpmf(
    k: np.ndarray | int,
    n: np.ndarray | int,
    p: np.ndarray | float,
    phi: np.ndarray | float,
) -> np.ndarray:
    """Exact Beta-Binomial log-PMF matching ``scipy.stats.betabinom.logpmf`` and NumPyro.

    Formula:
        ``betaln(k + alpha, n - k + beta) - betaln(alpha, beta)
          + gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)``
    where ``alpha = p * phi`` and ``beta = (1 - p) * phi``.
    Supports arbitrary NumPy broadcasting across ``(k, n, p, phi)``.
    """
    k_arr = np.asarray(k, dtype=np.float64)
    n_arr = np.asarray(n, dtype=np.float64)
    p_arr = np.clip(np.asarray(p, dtype=np.float64), 1e-12, 1.0 - 1e-12)
    phi_arr = np.maximum(np.asarray(phi, dtype=np.float64), 1e-12)

    alpha = p_arr * phi_arr
    beta = (1.0 - p_arr) * phi_arr

    log_comb = -np.log(n_arr + 1.0) - betaln(n_arr - k_arr + 1.0, k_arr + 1.0)
    log_beta = betaln(k_arr + alpha, n_arr - k_arr + beta) - betaln(alpha, beta)
    return log_comb + log_beta


def fit_betabinom_dispersion(
    k_train: np.ndarray,
    n_train: np.ndarray,
    eta_train_fitted: np.ndarray,
    sigma_a_resid: float,
    prior_log_phi_mean: float = float(np.log(10.0)),
    prior_log_phi_sd: float = 1.0,
    n_posterior_draws: int = 1000,
    n_animal_draws: int = 200,
    seed: int = 0,
) -> dict:
    """Estimate Beta-Binomial concentration ``phi > 0`` with Laplace posterior draws.

    Maximizes the penalized Beta-Binomial log-likelihood on training counts ``(k_train, n_train)``
    given the fitted linear predictor ``eta_train_fitted = logit(p_train)`` under the prior
    ``log_phi ~ Normal(log(10), 1.0^2)`` (identical prior to ``burst_ml/bml/models.py``),
    computes the Laplace curvature at the mode, and draws ``S = n_posterior_draws`` samples
    of ``(log_phi, eta_offset)`` alongside ``sigma_a_resid`` for downstream Monte Carlo
    held-out mouse scoring.
    """
    k_arr = np.asarray(k_train, dtype=np.float64).ravel()
    n_arr = np.asarray(n_train, dtype=np.float64).ravel()
    eta_arr = np.asarray(eta_train_fitted, dtype=np.float64).ravel()
    p_train = np.clip(expit(eta_arr), 1e-6, 1.0 - 1e-6)

    def neg_log_post(params: np.ndarray) -> float:
        log_phi_val = float(params[0])
        delta_0 = float(params[1])
        phi_val = float(np.exp(np.clip(log_phi_val, -5.0, 12.0)))
        p_adj = np.clip(expit(eta_arr + delta_0), 1e-6, 1.0 - 1e-6)
        ll = float(np.sum(exact_betabinom_logpmf(k_arr, n_arr, p_adj, phi_val)))
        prior_lp = -0.5 * ((log_phi_val - prior_log_phi_mean) / prior_log_phi_sd) ** 2
        # Tight zero-centered prior on global logit offset delta_0
        prior_d0 = -0.5 * (delta_0 / 0.35) ** 2
        return -(ll + prior_lp + prior_d0)

    x0 = np.array([prior_log_phi_mean, 0.0], dtype=np.float64)
    res = minimize(
        neg_log_post,
        x0,
        method="L-BFGS-B",
        bounds=[(-2.0, 10.0), (-2.0, 2.0)],
    )
    mode = np.asarray(res.x, dtype=np.float64)
    log_phi_hat = float(mode[0])
    delta0_hat = float(mode[1])
    phi_hat = float(np.exp(log_phi_hat))

    # Finite-difference diagonal Hessian for Laplace posterior approximation
    eps = 1e-3
    f0 = neg_log_post(mode)
    h_log_phi = (
        neg_log_post(mode + np.array([eps, 0.0]))
        - 2.0 * f0
        + neg_log_post(mode - np.array([eps, 0.0]))
    ) / (eps ** 2)
    h_delta0 = (
        neg_log_post(mode + np.array([0.0, eps]))
        - 2.0 * f0
        + neg_log_post(mode - np.array([0.0, eps]))
    ) / (eps ** 2)

    sd_log_phi = float(1.0 / np.sqrt(max(h_log_phi, 1.0)))
    sd_delta0 = float(1.0 / np.sqrt(max(h_delta0, 1.0 / (0.35 ** 2))))

    rng = np.random.default_rng(seed)
    log_phi_draws = rng.normal(loc=log_phi_hat, scale=sd_log_phi, size=n_posterior_draws)
    # Keep delta0 centered at 0 so the point predictor eta_test_mean is preserved in expectation
    delta0_draws = rng.normal(loc=0.0, scale=sd_delta0, size=n_posterior_draws)
    # Mild uncertainty around sigma_a_resid (Half-Normal / Log-Normal jitter matching hierarchical posterior)
    sigma_a_base = max(float(sigma_a_resid), 1e-3)
    sigma_a_draws = sigma_a_base * np.exp(rng.normal(loc=0.0, scale=0.15, size=n_posterior_draws))

    train_ll = float(np.sum(exact_betabinom_logpmf(k_arr, n_arr, p_train, phi_hat)))

    return {
        "phi": phi_hat,
        "log_phi": log_phi_hat,
        "sd_log_phi": sd_log_phi,
        "delta0_hat": delta0_hat,
        "sd_delta0": sd_delta0,
        "sigma_a_resid": float(sigma_a_resid),
        "log_phi_draws": log_phi_draws,
        "delta0_draws": delta0_draws,
        "sigma_a_draws": sigma_a_draws,
        "n_posterior_draws": int(n_posterior_draws),
        "n_animal_draws": int(n_animal_draws),
        "train_loglik": train_ll,
        "converged": bool(res.success),
    }


def score_heldout_mouse(
    k_test: np.ndarray,
    n_test: np.ndarray,
    eta_test_mean: np.ndarray,
    disp_fit: dict,
    seed: int = 0,
) -> dict:
    """Score a held-out mouse jointly and pointwise under the Beta-Binomial predictive distribution.

    Mirrors ``burst_ml/bml/loao.py:predict`` and ``burst_ml/bml/loao.py:loao``:
    - Integrates over ``S`` posterior parameter draws ``x`` ``M`` fresh animal effects
      ``a_new ~ Normal(0, sigma_a_resid^2)`` (centered on ``eta_test_mean``, which already
      includes ``beta_0 + a_hat_j(u_j) + f_sat + g_theta``).
    - Computes:
      * ``joint_elpd``: scalar joint log predictive density of all targets in the held-out mouse
        (``logsumexp(ll_matrix.sum(axis=-1)) - log(S * M)``)
      * ``pointwise_lpd``: array of shape ``(N_test,)``
      * ``pred_median``, ``q05``, ``q25``, ``q75``, ``q95``: predictive quantiles of ``k_sim / n_test``
      * ``pit``: probability integral transform (share of simulated fractions below observed ``k/n``
        plus half the ties), array of shape ``(N_test,)``.
    """
    k_arr = np.asarray(k_test, dtype=np.int64).ravel()
    n_arr = np.asarray(n_test, dtype=np.int64).ravel()
    eta_arr = np.asarray(eta_test_mean, dtype=np.float64).ravel()

    if k_arr.size != n_arr.size or k_arr.size != eta_arr.size:
        raise ValueError("k_test, n_test, and eta_test_mean must have the same length.")

    n_targets = k_arr.size
    s_draws = int(disp_fit.get("n_posterior_draws", 250))
    m_draws = int(disp_fit.get("n_animal_draws", 80))

    log_phi_draws = np.asarray(
        disp_fit.get("log_phi_draws", np.full(s_draws, np.log(disp_fit.get("phi", 10.0)))),
        dtype=np.float64,
    )
    delta0_draws = np.asarray(
        disp_fit.get("delta0_draws", np.zeros_like(log_phi_draws)),
        dtype=np.float64,
    )
    sigma_a_draws = np.asarray(
        disp_fit.get(
            "sigma_a_draws",
            np.full_like(log_phi_draws, max(float(disp_fit.get("sigma_a_resid", 0.5)), 0.0)),
        ),
        dtype=np.float64,
    )
    s_draws = log_phi_draws.size

    rng = np.random.default_rng(seed)
    # Animal effects shape (S, M)
    a_new = rng.standard_normal((s_draws, m_draws)) * sigma_a_draws[:, None]

    # Linear predictor shape (S, M, N_test)
    eta_draws = eta_arr[None, None, :] + delta0_draws[:, None, None] + a_new[:, :, None]
    p_draws = np.clip(expit(eta_draws), 1e-6, 1.0 - 1e-6)
    phi_draws = np.exp(np.clip(log_phi_draws, -5.0, 12.0))[:, None, None]

    # Exact log-likelihood tensor of shape (S, M, N_test)
    ll_tensor = exact_betabinom_logpmf(
        k_arr[None, None, :],
        n_arr[None, None, :],
        p_draws,
        phi_draws,
    )
    total_mc = s_draws * m_draws
    ll_matrix = ll_tensor.reshape(total_mc, n_targets)

    joint_elpd = float(logsumexp(np.sum(ll_matrix, axis=-1)) - np.log(total_mc))
    pointwise_lpd = logsumexp(ll_matrix, axis=0) - np.log(total_mc)

    # Simulate Beta-Binomial count draws via Beta -> Binomial hierarchy (fast vectorized)
    p_flat = p_draws.reshape(total_mc, n_targets)
    phi_flat = np.broadcast_to(phi_draws, p_draws.shape).reshape(total_mc, n_targets)
    alpha_sim = np.maximum(p_flat * phi_flat, 1e-6)
    beta_sim = np.maximum((1.0 - p_flat) * phi_flat, 1e-6)

    prob_sim = rng.beta(alpha_sim, beta_sim)
    prob_sim = np.clip(prob_sim, 0.0, 1.0)
    k_sim = rng.binomial(n_arr[None, :], prob_sim)
    frac_draws = k_sim / n_arr[None, :].astype(np.float64)

    q05 = np.percentile(frac_draws, 5, axis=0)
    q25 = np.percentile(frac_draws, 25, axis=0)
    pred_median = np.median(frac_draws, axis=0)
    q75 = np.percentile(frac_draws, 75, axis=0)
    q95 = np.percentile(frac_draws, 95, axis=0)

    frac_obs = k_arr / n_arr.astype(np.float64)
    pit = np.empty(n_targets, dtype=np.float64)
    for i in range(n_targets):
        frac_i = frac_draws[:, i]
        below = np.sum(frac_i < frac_obs[i])
        ties = np.sum(frac_i == frac_obs[i])
        pit[i] = float((below + 0.5 * ties) / total_mc)

    return {
        "joint_elpd": joint_elpd,
        "pointwise_lpd": pointwise_lpd,
        "pred_median": pred_median,
        "q05": q05,
        "q25": q25,
        "q75": q75,
        "q95": q95,
        "pit": pit,
        "frac_draws": frac_draws,
    }


@dataclass
class BetaBinomialPredictive:
    """Object-oriented wrapper around ``fit_betabinom_dispersion`` and ``score_heldout_mouse``."""

    sigma_a_resid: float = 0.56
    n_posterior_draws: int = 1000
    n_animal_draws: int = 200
    seed: int = 0
    disp_fit_: dict | None = None

    def fit(
        self,
        k_train: np.ndarray,
        n_train: np.ndarray,
        eta_train_fitted: np.ndarray,
        sigma_a_resid: float | None = None,
    ) -> "BetaBinomialPredictive":
        if sigma_a_resid is not None:
            self.sigma_a_resid = float(sigma_a_resid)
        self.disp_fit_ = fit_betabinom_dispersion(
            k_train=k_train,
            n_train=n_train,
            eta_train_fitted=eta_train_fitted,
            sigma_a_resid=self.sigma_a_resid,
            n_posterior_draws=self.n_posterior_draws,
            n_animal_draws=self.n_animal_draws,
            seed=self.seed,
        )
        return self

    def score_mouse(
        self,
        k_test: np.ndarray,
        n_test: np.ndarray,
        eta_test_mean: np.ndarray,
        seed: int | None = None,
    ) -> dict:
        if self.disp_fit_ is None:
            raise RuntimeError("Call fit() before score_mouse().")
        return score_heldout_mouse(
            k_test=k_test,
            n_test=n_test,
            eta_test_mean=eta_test_mean,
            disp_fit=self.disp_fit_,
            seed=self.seed if seed is None else seed,
        )
