"""Unit tests for Piece 4 (`final_model/trajectory_learner.py`):
Within-Mouse Demeaned Trajectory-Residual Learner & Joint Beta-Binomial Predictive Integration.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.special import expit, logit
from scipy.stats import betabinom

from final_model.trajectory_learner import (
    BetaBinomialPredictive,
    BurstTargetSequence,
    PhysicsGatedBurstModel,
    WithinMouseTrajectoryRidge,
    build_burst_sequences_from_arrays,
    demean_by_mouse,
    exact_betabinom_logpmf,
    fit_betabinom_dispersion,
    fit_trajectory_ridge,
    score_heldout_mouse,
)


def _synthetic_within_mouse_dataset(seed: int = 42):
    rng = np.random.default_rng(seed)
    mouse_ids = np.repeat(np.arange(1, 7), 6)  # 6 mice x 6 targets = 36 rows
    n_samples = mouse_ids.size
    n_features = 6

    z_raw = rng.normal(0.0, 1.0, size=(n_samples, n_features))
    theta_true = np.array([0.45, -0.30, 0.25, -0.15, 0.10, 0.0], dtype=np.float64)

    dz_true = demean_by_mouse(z_raw, mouse_ids)
    noise = demean_by_mouse(rng.normal(0.0, 0.08, size=n_samples), mouse_ids)
    r_clean = dz_true @ theta_true + noise
    return z_raw, r_clean, mouse_ids, theta_true


def test_mouse_intercept_invariance_ridge():
    """Adding arbitrary per-mouse offsets (+10.0 to Mouse 1, -5.0 to Mouse 2, etc.)
    to r_train or z_train leaves WithinMouseTrajectoryRidge.theta and predict_residual
    identical to within 1e-12.
    """
    z_train, r_train, mouse_ids, _ = _synthetic_within_mouse_dataset(seed=101)
    model_base = fit_trajectory_ridge(z_train, r_train, mouse_ids)

    # Arbitrary per-mouse offsets on both y/r and every feature column of z_train
    r_offsets_per_mouse = {1: 10.0, 2: -5.0, 3: 42.5, 4: -19.25, 5: 0.0, 6: 123.456}
    rng = np.random.default_rng(202)
    z_offsets_per_mouse = {m: rng.uniform(-50.0, 50.0, size=z_train.shape[1]) for m in range(1, 7)}

    r_shifted = r_train.copy()
    z_shifted = z_train.copy()
    for i, m in enumerate(mouse_ids):
        r_shifted[i] += r_offsets_per_mouse[int(m)]
        z_shifted[i] += z_offsets_per_mouse[int(m)]

    model_shifted = fit_trajectory_ridge(z_shifted, r_shifted, mouse_ids)

    np.testing.assert_allclose(model_base.theta, model_shifted.theta, atol=1e-12, rtol=1e-12)
    assert model_base.alpha == pytest.approx(model_shifted.alpha, rel=1e-12, abs=1e-12)
    assert model_base.inner_cv_gain == pytest.approx(model_shifted.inner_cv_gain, rel=1e-12, abs=1e-12)

    # Test-time invariance on held-out mice (e.g. Mice 7 and 8)
    mouse_test = np.repeat(np.array([7, 8]), 6)
    z_test = rng.normal(0.0, 1.0, size=(12, z_train.shape[1]))
    z_test_shifted = z_test.copy()
    z_test_shifted[mouse_test == 7] += np.array([15.0, -8.0, 3.3, 100.0, -45.0, 7.7])
    z_test_shifted[mouse_test == 8] += np.array([-25.0, 18.0, -9.9, -12.0, 60.0, -1.1])

    pred_base = model_base.predict_residual(z_test, mouse_test)
    pred_shifted = model_shifted.predict_residual(z_test_shifted, mouse_test)

    np.testing.assert_allclose(pred_base, pred_shifted, atol=1e-12, rtol=1e-12)
    # Predictions within each test mouse must sum to 0
    for m in [7, 8]:
        assert abs(np.sum(pred_base[mouse_test == m])) < 1e-12


def test_ridge_shrinks_pure_noise_to_zero():
    """When trajectory features have no within-mouse relationship with residuals,
    inner-LOAO shrinkage gate shrinks theta toward zero.
    """
    rng = np.random.default_rng(999)
    mouse_ids = np.repeat(np.arange(1, 7), 6)
    z_train = rng.normal(0.0, 1.0, size=(36, 6))
    # Construct residuals completely orthogonal to dz_train in every fold
    r_zero = np.zeros(36, dtype=np.float64)
    fit_null = fit_trajectory_ridge(z_train, r_zero, mouse_ids)
    np.testing.assert_allclose(fit_null.theta, np.zeros(6), atol=1e-15)
    assert np.isinf(fit_null.alpha)


def test_t_gate_exact_reduction_at_zero_psi():
    """At psi = [0, 0, 0], D_eff(psi) equals dose to within 1e-15, and
    predict_residual equals 0 to within 1e-15.
    """
    rng = np.random.default_rng(303)
    mouse_ids = np.repeat(np.arange(1, 7), 6)
    n_targets = mouse_ids.size
    doses = rng.uniform(0.15, 3.5, size=n_targets)

    h2_list = [rng.uniform(10.0, 500.0, size=rng.integers(60, 180)) for _ in range(n_targets)]
    chi_list = [rng.normal(0.0, 1.0, size=h2.size) for h2 in h2_list]
    f0_list = [rng.normal(0.0, 1.0, size=h2.size) for h2 in h2_list]
    bb_list = [rng.normal(0.0, 1.0, size=h2.size) for h2 in h2_list]

    sequences = build_burst_sequences_from_arrays(
        doses=doses,
        mouse_ids=mouse_ids,
        h2_list=h2_list,
        chi_z_list=chi_list,
        f0_z_list=f0_list,
        bb_z_list=bb_list,
    )

    gate_model = PhysicsGatedBurstModel(psi=np.zeros(3, dtype=np.float64), beta1=1.15, tau=0.25)
    d_eff_zero = gate_model.effective_dose(sequences, psi=np.zeros(3, dtype=np.float64))

    np.testing.assert_allclose(d_eff_zero, doses, atol=1e-15, rtol=1e-15)
    resid_zero = gate_model.predict_residual(sequences, psi=np.zeros(3, dtype=np.float64))
    np.testing.assert_allclose(resid_zero, np.zeros(n_targets), atol=1e-15)

    # Also test fitting T-Gate and verifying mouse-intercept invariance on y_train
    psi_true = np.array([0.2, -0.15, 0.1], dtype=np.float64)
    y_sim = gate_model.predict_within_mouse_term(sequences, psi=psi_true)

    fitted_1 = PhysicsGatedBurstModel(lambda_psi=1.0).fit(sequences, y_sim, beta1=1.15, tau=0.25)
    y_sim_shifted = y_sim + mouse_ids * 7.5 - 12.0
    fitted_2 = PhysicsGatedBurstModel(lambda_psi=1.0).fit(sequences, y_sim_shifted, beta1=1.15, tau=0.25)

    np.testing.assert_allclose(fitted_1.psi, fitted_2.psi, atol=1e-7, rtol=1e-6)
    assert fitted_1.objective_value <= fitted_1.null_objective_value


def test_exact_betabinom_logpmf_matches_scipy():
    """exact_betabinom_logpmf matches scipy.stats.betabinom.logpmf to within 1e-12."""
    rng = np.random.default_rng(404)
    n = rng.integers(500, 85000, size=50)
    p = rng.uniform(0.01, 0.85, size=50)
    phi = rng.uniform(3.0, 60.0, size=50)
    k = rng.binomial(n, p)

    alpha = p * phi
    beta = (1.0 - p) * phi

    ours = exact_betabinom_logpmf(k, n, p, phi)
    ref = betabinom.logpmf(k, n, alpha, beta)

    np.testing.assert_allclose(ours, ref, atol=1e-12, rtol=1e-12)

    # Also test 3D tensor broadcasting (S, M, N_test)
    p_3d = rng.uniform(0.05, 0.65, size=(4, 5, 6))
    phi_3d = rng.uniform(5.0, 25.0, size=(4, 1, 1))
    k_1d = np.array([15, 120, 450, 800, 30, 210], dtype=np.int64)
    n_1d = np.array([1000, 2000, 3000, 4000, 1500, 2500], dtype=np.int64)

    ours_3d = exact_betabinom_logpmf(k_1d[None, None, :], n_1d[None, None, :], p_3d, phi_3d)
    ref_3d = betabinom.logpmf(
        k_1d[None, None, :],
        n_1d[None, None, :],
        p_3d * phi_3d,
        (1.0 - p_3d) * phi_3d,
    )
    np.testing.assert_allclose(ours_3d, ref_3d, atol=1e-12, rtol=1e-12)


def test_score_heldout_mouse_calibration_and_structure():
    """score_heldout_mouse returns valid quantiles (0 <= q05 <= q25 <= pred_median <= q75 <= q95 <= 1),
    pit in [0, 1], and finite joint_elpd.
    """
    rng = np.random.default_rng(505)
    n_train = rng.integers(5000, 40000, size=30)
    eta_train = rng.uniform(-2.8, -0.4, size=30)
    phi_true = 14.0
    p_train = expit(eta_train)
    prob_train = rng.beta(p_train * phi_true, (1.0 - p_train) * phi_true)
    k_train = rng.binomial(n_train, prob_train)

    disp = fit_betabinom_dispersion(
        k_train=k_train,
        n_train=n_train,
        eta_train_fitted=eta_train,
        sigma_a_resid=0.52,
        n_posterior_draws=300,
        n_animal_draws=60,
        seed=12,
    )
    assert disp["phi"] > 0.0
    assert np.isfinite(disp["log_phi"])
    assert np.isfinite(disp["train_loglik"])

    n_test = np.array([12000, 18500, 22000, 15000, 28000, 19500], dtype=np.int64)
    eta_test = np.array([-2.4, -1.9, -1.5, -1.2, -0.9, -0.7], dtype=np.float64)
    p_test = expit(eta_test + 0.15)
    k_test = np.round(n_test * p_test).astype(np.int64)

    scored = score_heldout_mouse(
        k_test=k_test,
        n_test=n_test,
        eta_test_mean=eta_test,
        disp_fit=disp,
        seed=77,
    )

    assert np.isfinite(scored["joint_elpd"])
    assert scored["pointwise_lpd"].shape == (6,)
    assert np.all(np.isfinite(scored["pointwise_lpd"]))

    q05 = scored["q05"]
    q25 = scored["q25"]
    med = scored["pred_median"]
    q75 = scored["q75"]
    q95 = scored["q95"]
    pit = scored["pit"]

    assert np.all(0.0 <= q05)
    assert np.all(q05 <= q25)
    assert np.all(q25 <= med)
    assert np.all(med <= q75)
    assert np.all(q75 <= q95)
    assert np.all(q95 <= 1.0)
    assert np.all((0.0 <= pit) & (pit <= 1.0))

    # Also verify OOP wrapper BetaBinomialPredictive
    bb_pred = BetaBinomialPredictive(
        sigma_a_resid=0.52,
        n_posterior_draws=200,
        n_animal_draws=50,
        seed=12,
    ).fit(k_train, n_train, eta_train)
    scored_oop = bb_pred.score_mouse(k_test, n_test, eta_test, seed=77)
    assert np.isfinite(scored_oop["joint_elpd"])
