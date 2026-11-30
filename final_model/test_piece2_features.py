"""Unit tests for Piece 2 (Trajectory Feature Extraction) in ``final_model.features``."""

from __future__ import annotations

import numpy as np

from final_model import DZ_COLS, RESULTS_DIR, U_COLS, Z_COLS
from final_model.features import (
    all_sonicated_targets,
    build_feature_table,
    extract_raw_animal_features,
    extract_raw_target_features,
    recordings_for,
)


def test_sonicated_targets_mapping():
    pairs = all_sonicated_targets()
    assert len(pairs) == 143
    # Mouse 1 has 5 sonicated targets (T3 is unsonicated control)
    m1_targets = [t for m, t in pairs if m == 1]
    assert m1_targets == [1, 2, 4, 5, 6]
    assert recordings_for(1, 1) == ["Target1", "Target2", "Target3"]
    assert recordings_for(1, 2) == ["Target2_Repeat"]
    assert recordings_for(1, 3) == []
    assert recordings_for(17, 6) == ["Target5Repeat"]
    for m in range(2, 25):
        m_targets = [t for mouse, t in pairs if mouse == m]
        assert m_targets == [1, 2, 3, 4, 5, 6]


def test_feature_table_completeness_and_finiteness():
    df, stats = build_feature_table(save_csv=True)
    assert len(df) == 143
    assert df["mouse"].nunique() == 24
    assert set(df["mouse"].unique()) == set(range(1, 25))

    check_cols = list(Z_COLS) + list(DZ_COLS) + list(U_COLS) + ["dose", "log_dose"]
    for col in check_cols:
        assert col in df.columns, f"Missing column {col}"
        vals = df[col].to_numpy(dtype=float)
        assert np.all(np.isfinite(vals)), f"Non-finite values found in {col}"

    csv_path = RESULTS_DIR / "all_mice_trajectory_features.csv"
    assert csv_path.exists()


def test_label_free_standardization():
    df, _ = build_feature_table(save_csv=False)

    # Z_COLS standardized over all 143 targets with ddof=0
    for col in Z_COLS:
        vals = df[col].to_numpy(dtype=float)
        assert np.isclose(np.mean(vals), 0.0, atol=1e-12), f"{col} mean != 0"
        assert np.isclose(np.std(vals, ddof=0), 1.0, atol=1e-12), f"{col} std != 1"

    # U_COLS standardized over all 24 mice with ddof=0
    animal_df = df[["mouse", *U_COLS]].drop_duplicates("mouse")
    assert len(animal_df) == 24
    for col in U_COLS:
        vals = animal_df[col].to_numpy(dtype=float)
        assert np.isclose(np.mean(vals), 0.0, atol=1e-12), f"{col} mean != 0 across 24 mice"
        assert np.isclose(np.std(vals, ddof=0), 1.0, atol=1e-12), f"{col} std != 1 across 24 mice"


def test_within_mouse_centering_sums_to_zero():
    df, _ = build_feature_table(save_csv=False)
    for mouse in range(1, 25):
        sub = df[df["mouse"] == mouse]
        for dz_col in DZ_COLS:
            s = float(sub[dz_col].sum())
            assert abs(s) < 1e-11, f"Mouse {mouse} {dz_col} sum={s} exceeds 1e-11"


def test_reference_recordings_mice_1_to_8():
    raw_targets = extract_raw_target_features()
    raw_animals = extract_raw_animal_features(raw_targets).set_index("mouse")

    expected_positions = {
        1: (1, "Target1"),
        2: (4, "Target4"),
        3: (1, "Target1"),
        4: (5, "Target5"),
        5: (1, "Target1"),
        6: (4, "Target4"),
        7: (1, "Target1"),
        8: (4, "Target4"),
    }
    for mouse, (exp_pos, exp_rec) in expected_positions.items():
        row = raw_animals.loc[mouse]
        assert int(row["ref_position"]) == exp_pos, f"Mouse {mouse} ref_position != {exp_pos}"
        assert str(row["ref_recording"]) == exp_rec, f"Mouse {mouse} ref_recording != {exp_rec}"
