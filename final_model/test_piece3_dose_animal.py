"""Unit tests for Piece 3: Stage 1 Monotone Saturating Dose Curve & Stage 2 Animal Baseline."""

from __future__ import annotations

import numpy as np
import pytest

from final_model.dose_and_animal import (
    AnimalCalibrationModel,
    SaturatingDoseCurve,
    fit_animal_calibration,
    fit_dose_curve,
    phi_sat,
)


def test_phi_sat_zero_tau_is_identity() -> None:
    ell = np.linspace(-2.5, 2.5, 101)
    out = phi_sat(ell, tau=0.0)
    assert np.max(np.abs(out - ell)) < 1e-15


def test_phi_sat_origin_is_zero_for_all_tau() -> None:
    for tau in np.linspace(0.0, 1.0, 21):
        val = float(phi_sat(0.0, tau=float(tau)))
        assert abs(val) < 1e-15


def test_phi_sat_strictly_increasing_and_concave() -> None:
    grid = np.linspace(-2.0, 2.0, 100)
    for tau in [0.05, 0.25, 0.5, 0.75, 0.95, 1.0]:
        vals = phi_sat(grid, tau=tau)
        first_diff = np.diff(vals)
        second_diff = np.diff(vals, n=2)
        assert np.all(first_diff > 0.0), f"Not strictly increasing for tau={tau}"
        assert np.all(second_diff < 0.0), f"Not strictly concave for tau={tau}"


def test_fit_dose_curve_linear_recovers_exact_ols() -> None:
    rng = np.random.default_rng(42)
    mouse_ids = np.repeat(np.arange(1, 7), 6)
    ell = rng.uniform(-1.2, 1.2, size=len(mouse_ids))
    true_beta0 = -1.35
    true_beta1 = 1.15
    true_offsets = {1: -0.6, 2: 0.8, 3: -0.5, 4: 0.2, 5: -0.1, 6: 0.2}
    y = np.array(
        [true_beta0 + true_offsets[int(m)] + true_beta1 * l for m, l in zip(mouse_ids, ell)],
        dtype=float,
    )

    curve = fit_dose_curve(ell, y, mouse_ids, saturate=False)
    assert isinstance(curve, SaturatingDoseCurve)
    assert curve.tau == 0.0
    assert abs(curve.beta0 - true_beta0) < 1e-12
    assert abs(curve.beta1 - true_beta1) < 1e-12
    for m, off in true_offsets.items():
        assert abs(curve.mouse_offsets[m] - off) < 1e-12
    assert abs(sum(curve.mouse_offsets.values())) < 1e-12


def test_within_mouse_residuals_sum_to_zero() -> None:
    rng = np.random.default_rng(123)
    mouse_ids = np.array([1] * 5 + [2] * 6 + [3] * 6 + [4] * 6 + [5] * 6 + [6] * 6)
    ell = rng.normal(0.0, 0.7, size=len(mouse_ids))
    y = -1.2 + 0.9 * phi_sat(ell, tau=0.6) + rng.normal(0.0, 0.3, size=len(mouse_ids))

    curve = fit_dose_curve(ell, y, mouse_ids, saturate=True)
    resids = curve.within_mouse_residuals(ell, y, mouse_ids)
    assert resids.shape == y.shape
    for m in np.unique(mouse_ids):
        m_sum = float(np.sum(resids[mouse_ids == m]))
        assert abs(m_sum) < 1e-12, f"Residuals for mouse {m} summed to {m_sum}"


def test_fit_animal_calibration_j5_and_j6_and_smooth_shrinkage() -> None:
    rng = np.random.default_rng(7)
    for n_mice in (5, 6):
        u_animal = rng.normal(0.0, 1.0, size=(n_mice, 2))
        a_offsets = 0.55 * u_animal[:, 0] - 0.1 * u_animal[:, 1] + rng.normal(0.0, 0.1, size=n_mice)
        a_offsets -= np.mean(a_offsets)

        model = fit_animal_calibration(u_animal, a_offsets)
        assert isinstance(model, AnimalCalibrationModel)
        assert model.gamma.shape == (2,)
        assert model.u_mean.shape == (2,)
        assert model.sigma_a_resid >= 0.25

        preds = model.predict_offset(u_animal)
        assert preds.shape == (n_mice,)
        single_pred = model.predict_offset(u_animal[0])
        assert np.isscalar(single_pred) or single_pred.ndim == 0
        assert abs(float(single_pred) - float(preds[0])) < 1e-12

        # Check smooth monotonic norm shrinkage as alpha increases
        norms = []
        for alpha in [0.1, 1.0, 10.0, 100.0, 1000.0]:
            m_alpha = fit_animal_calibration(
                u_animal, a_offsets, alpha_grid=np.array([alpha])
            )
            norms.append(float(np.linalg.norm(m_alpha.gamma)))
        assert all(norms[i] >= norms[i + 1] - 1e-12 for i in range(len(norms) - 1))
        assert norms[0] > norms[-1]
