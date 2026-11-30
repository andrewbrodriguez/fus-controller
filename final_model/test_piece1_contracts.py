"""Unit tests for Piece 1 (final_model/contracts.py)."""

from __future__ import annotations

import numpy as np
import pytest

from final_model.contracts import (
    MOUSE1_MAP,
    all_sonicated_targets,
    center_within_mouse,
    clip_logit,
    load_training_labels,
    recordings_for,
    smoothed_logit,
    variance_decomposition,
)


def test_recordings_for_mouse1_and_others() -> None:
    assert recordings_for(1, 1) == ["Target1", "Target2", "Target3"]
    assert recordings_for(1, 2) == ["Target2_Repeat"]
    assert recordings_for(1, 3) == []
    assert recordings_for(1, 4) == ["Target4"]
    assert recordings_for(1, 5) == ["Target5"]
    assert recordings_for(1, 6) == ["Target6"]
    for m in range(2, 25):
        for t in range(1, 7):
            if (m, t) == (17, 6):
                assert recordings_for(m, t) == ["Target5Repeat"]
            else:
                assert recordings_for(m, t) == [f"Target{t}"]
    assert set(MOUSE1_MAP.keys()) == {1, 2, 4, 5, 6}


def test_all_sonicated_targets_143_rows_and_matches_labels() -> None:
    df_all = all_sonicated_targets()
    assert len(df_all) == 143
    assert df_all["mouse"].nunique() == 24
    assert set(df_all.columns) >= {"mouse", "target", "recordings", "dose", "log_dose"}
    assert np.all(df_all["dose"] > 0.0)
    assert np.allclose(df_all["log_dose"], np.log(df_all["dose"]))

    # Verify Mouse 1 has 5 targets (no T3) and Mice 2..24 have 6 targets each
    assert set(df_all[df_all["mouse"] == 1]["target"]) == {1, 2, 4, 5, 6}
    for m in range(2, 25):
        assert set(df_all[df_all["mouse"] == m]["target"]) == {1, 2, 3, 4, 5, 6}

    # Matches load_training_labels() doses on labeled mice to within 1e-3
    df_train = load_training_labels()
    merged = df_train.merge(df_all, on=["mouse", "target"], suffixes=("_label", "_cache"))
    assert len(merged) == len(df_train)
    assert np.max(np.abs(merged["dose_label"] - merged["dose_cache"])) < 1e-3


def test_load_training_labels_contract() -> None:
    df = load_training_labels()
    assert len(df) in (35, 47)
    assert df["mouse"].nunique() in (6, 8)
    assert set(df["mouse"].unique()) <= {1, 2, 3, 4, 5, 6, 7, 8}
    assert not ((df["mouse"] == 1) & (df["target"] == 3)).any()

    expected_cols = {
        "mouse",
        "target",
        "k",
        "n",
        "frac",
        "dose",
        "log_dose",
        "y_logit",
        "y_logit_clip",
    }
    assert set(df.columns) == expected_cols
    assert np.all(df["k"] > 0)
    assert np.all(df["n"] > df["k"])
    assert np.allclose(df["frac"], df["k"] / df["n"])
    assert np.allclose(df["log_dose"], np.log(df["dose"]))

    r = float(np.corrcoef(df["y_logit"], df["y_logit_clip"])[0, 1])
    assert r > 0.9999


def test_logit_helpers() -> None:
    k = np.array([0, 50, 100])
    n = np.array([100, 100, 100])
    sm = smoothed_logit(k, n)
    assert sm.dtype == np.float64
    assert np.isclose(sm[1], 0.0)
    assert sm[0] < 0.0 < sm[2]
    assert np.all(np.isfinite(sm))

    cl = clip_logit(np.array([0.0, 0.5, 1.0]), eps=1e-3)
    assert cl.dtype == np.float64
    assert np.isclose(cl[1], 0.0)
    assert np.all(np.isfinite(cl))


def test_center_within_mouse_1d_and_2d() -> None:
    mice = np.array([1, 1, 1, 2, 2, 3, 3, 3, 3])
    v1 = np.array([1.0, 2.0, 3.0, 10.0, 20.0, -4.0, -2.0, 2.0, 4.0])
    c1 = center_within_mouse(v1, mice)
    assert c1.shape == v1.shape
    for m in np.unique(mice):
        assert abs(np.mean(c1[mice == m])) < 1e-12

    rng = np.random.default_rng(42)
    v2 = rng.normal(size=(len(mice), 6))
    c2 = center_within_mouse(v2, mice)
    assert c2.shape == v2.shape
    for m in np.unique(mice):
        assert np.max(np.abs(np.mean(c2[mice == m], axis=0))) < 1e-12

    with pytest.raises(ValueError):
        center_within_mouse(v1, mice[:-1])


def test_variance_decomposition_numbers() -> None:
    vd = variance_decomposition()
    assert 0.24 <= vd["between_mouse_share"] <= 0.36
    assert np.isclose(vd["between_mouse_share"] + vd["within_mouse_share"], 1.0)
    assert 1.45 <= vd["shared_slope"] <= 1.56
    assert 0.65 <= vd["rm_corr"] <= 0.72
    assert np.isclose(vd["within_dose_explained_share"], vd["rm_corr"] ** 2)
    assert np.isclose(
        vd["within_dose_explained_share"] + vd["within_residual_unexplained_share"],
        1.0,
    )
