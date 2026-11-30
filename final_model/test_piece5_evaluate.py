"""Unit tests for Piece 5 (final_model/evaluate.py):
6-fold LOAO Ablation Ladder, Within-Mouse Diagnostics, and Mice 7-8 External Predictions.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from final_model import RESULTS_DIR
from final_model.evaluate import (
    EXTERNAL_MODELS,
    EXTERNAL_REF_CELLS,
    LADDER_MODELS,
    main,
)


def test_piece5_evaluate_end_to_end() -> None:
    """Verify evaluate.main() runs end-to-end and generates all 6 required result files."""
    main()

    expected_files = [
        "ablation_scores.csv",
        "loao_predictions.csv",
        "loao_folds.csv",
        "within_mouse_feature_correlations.csv",
        "external_m7_m8_predictions.csv",
        "README.md",
    ]
    for fname in expected_files:
        fpath = RESULTS_DIR / fname
        assert fpath.exists(), f"Missing output artifact: {fpath}"
        assert fpath.stat().st_size > 100, f"Artifact {fpath} is unexpectedly empty"


def test_ablation_scores_no_nans_and_valid_calibration() -> None:
    """Verify ablation_scores.csv contains all ladder models, no NaNs, and valid calibration."""
    scores_path = RESULTS_DIR / "ablation_scores.csv"
    assert scores_path.exists()
    scores_df = pd.read_csv(scores_path)

    assert list(scores_df["model"]) == list(LADDER_MODELS)
    assert not scores_df.isna().any().any(), f"Found NaNs in ablation_scores.csv:\n{scores_df}"

    required_cols = {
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
    }
    assert required_cols <= set(scores_df.columns)

    by_model = scores_df.set_index("model")

    # Null model has R^2 == 0.0
    assert abs(float(by_model.loc["Null_no_acoustics", "r2"])) < 1e-12

    # B0_linear_dose has delta_elpd_vs_B0 == 0.0 and mice_better_vs_B0 == 0
    assert abs(float(by_model.loc["B0_linear_dose", "delta_elpd_vs_B0"])) < 1e-12
    assert int(by_model.loc["B0_linear_dose", "mice_better_vs_B0"]) == 0

    # Check calibration and finite RMSE/R2 across B0, BubbleBeat, and BubbleGPS
    for m_name in (
        "B0_linear_dose",
        "BubbleBeat",
        "BubbleGPS",
    ):
        assert 0.90 <= float(by_model.loc[m_name, "rmse"]) <= 1.40
        assert float(by_model.loc[m_name, "r2"]) >= 0.25
        assert float(by_model.loc[m_name, "within_rmse"]) <= 1.00
        assert float(by_model.loc[m_name, "cov90"]) >= 0.80
        assert 0.25 <= float(by_model.loc[m_name, "cov50"]) <= 0.80

    # Verify BubbleBeat and BubbleGPS strictly improve over B0_linear_dose on 8-fold LOAO RMSE and elpd
    b0_rmse = float(by_model.loc["B0_linear_dose", "rmse"])
    for m_name in ("BubbleBeat", "BubbleGPS"):
        assert float(by_model.loc[m_name, "rmse"]) < b0_rmse
        assert float(by_model.loc[m_name, "delta_elpd_vs_B0"]) > 0.0


def test_loao_predictions_and_folds_integrity() -> None:
    """Verify loao_predictions.csv (N targets x models) and loao_folds.csv (J mice x models)."""
    preds_df = pd.read_csv(RESULTS_DIR / "loao_predictions.csv")
    folds_df = pd.read_csv(RESULTS_DIR / "loao_folds.csv")

    assert len(preds_df) in (35 * len(LADDER_MODELS), 47 * len(LADDER_MODELS))
    assert len(folds_df) in (6 * len(LADDER_MODELS), 8 * len(LADDER_MODELS))
    assert not preds_df.isna().any().any()

    # Every row in loao_predictions must have ordered quantiles in [0, 1]
    q05 = preds_df["q05"].to_numpy(dtype=float)
    q25 = preds_df["q25"].to_numpy(dtype=float)
    med = preds_df["pred_median"].to_numpy(dtype=float)
    q75 = preds_df["q75"].to_numpy(dtype=float)
    q95 = preds_df["q95"].to_numpy(dtype=float)

    assert np.all((0.0 <= q05) & (q05 <= q25) & (q25 <= med) & (med <= q75) & (q75 <= q95) & (q95 <= 1.0))


def test_within_mouse_feature_correlations_completeness() -> None:
    """Verify within_mouse_feature_correlations.csv has 8 within-mouse and 3 animal features."""
    corr_df = pd.read_csv(RESULTS_DIR / "within_mouse_feature_correlations.csv")
    assert len(corr_df) == 11
    within_rows = corr_df[corr_df["level"] == "within_mouse_target"]
    between_rows = corr_df[corr_df["level"] == "between_mouse_animal"]
    assert len(within_rows) == 8
    assert len(between_rows) == 3

    for col in (
        "pearson_r_vs_sat_resid",
        "pearson_p_vs_sat_resid",
        "spearman_rho_vs_sat_resid",
        "pearson_r_vs_lin_resid",
    ):
        vals = corr_df[col].to_numpy(dtype=float)
        assert np.all(np.isfinite(vals))


def test_external_m7_m8_predictions_integrity() -> None:
    """Verify external_m7_m8_predictions.csv predicts all 12 targets of Mice 7-8 per model."""
    ext_df = pd.read_csv(RESULTS_DIR / "external_m7_m8_predictions.csv")
    assert not ext_df.isna().any().any()
    assert len(ext_df) == 12 * len(EXTERNAL_MODELS)
    assert set(ext_df["mouse"].unique()) == {7, 8}
    assert set(ext_df["target"].unique()) == {1, 2, 3, 4, 5, 6}
    assert np.all(ext_df["ref_cells_n"].to_numpy(dtype=int) > 0)

    q05 = ext_df["q05"].to_numpy(dtype=float)
    q25 = ext_df["q25"].to_numpy(dtype=float)
    med = ext_df["pred_median"].to_numpy(dtype=float)
    q75 = ext_df["q75"].to_numpy(dtype=float)
    q95 = ext_df["q95"].to_numpy(dtype=float)

    assert np.all(0.0 <= q05)
    assert np.all(q05 <= q25)
    assert np.all(q25 <= med)
    assert np.all(med <= q75)
    assert np.all(q75 <= q95)
    assert np.all(q95 <= 1.0)

    # Check within-mouse ranks are a permutation of 1..6 for every (model, mouse)
    for model_name in EXTERNAL_MODELS:
        for m_id in (7, 8):
            sub = ext_df[(ext_df["model"] == model_name) & (ext_df["mouse"] == m_id)]
            assert len(sub) == 6
            assert set(sub["rank_pred"].astype(int).tolist()) == {1, 2, 3, 4, 5, 6}
