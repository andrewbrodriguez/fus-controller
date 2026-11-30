"""Piece 1: Problem Formulation, Data Contracts & Variance Decomposition.

Implements the data loading, recording-to-target mapping, empirical-Bayes / clipped
logit transforms, within-mouse centering, and ANOVA / repeated-measures variance
decomposition specified in ``final_model/SPEC.md`` (Piece 1).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.special

from . import CACHE_RECORDINGS_CSV, LABELS_CSV

#: Mouse 1 exception mapping (Target 1 received 3 sonications; Target 2 received Target2_Repeat;
#: Target 3 is the unsonicated control; Targets 4-6 received Target4-Target6).
MOUSE1_MAP: dict[int, list[str]] = {
    1: ["Target1", "Target2", "Target3"],
    2: ["Target2_Repeat"],
    4: ["Target4"],
    5: ["Target5"],
    6: ["Target6"],
}


#: Mouse 17's sixth recording is saved as Target5Repeat in the archive (position 6).
MISNAMED_RECORDINGS: dict[tuple[int, int], list[str]] = {
    (17, 6): ["Target5Repeat"],
}


def recordings_for(mouse: int, target: int) -> list[str]:
    """Return recording names fired at ``target`` of ``mouse``, in firing order."""
    if mouse == 1:
        return list(MOUSE1_MAP.get(target, []))
    if (mouse, target) in MISNAMED_RECORDINGS:
        return list(MISNAMED_RECORDINGS[(mouse, target)])
    return [f"Target{target}"]


def all_sonicated_targets(recordings_csv: Path = CACHE_RECORDINGS_CSV) -> pd.DataFrame:
    """Return all 143 sonicated (mouse, target) pairs across Mice 1..24 with cumulative dose.

    Columns: ``mouse``, ``target``, ``recordings``, ``dose``, ``log_dose``.
    """
    rec_df = pd.read_csv(recordings_csv)
    rec_df["mouse"] = rec_df["mouse"].astype(int)
    dose_lookup: dict[tuple[int, str], float] = {
        (int(row["mouse"]), str(row["recording"])): float(row["dose"])
        for _, row in rec_df.iterrows()
    }

    rows: list[dict[str, object]] = []
    for mouse in range(1, 25):
        for target in range(1, 7):
            recs = recordings_for(mouse, target)
            if not recs:
                continue
            dose = float(sum(dose_lookup[(mouse, r)] for r in recs))
            rows.append(
                {
                    "mouse": mouse,
                    "target": target,
                    "recordings": recs,
                    "dose": dose,
                    "log_dose": float(np.log(dose)),
                }
            )
    return pd.DataFrame(rows)


def smoothed_logit(k: np.ndarray | pd.Series, n: np.ndarray | pd.Series) -> np.ndarray:
    """Empirical-Bayes / Laplace-smoothed logit: ``logit((k + 0.5) / (n + 1.0))``."""
    k_arr = np.asarray(k, dtype=np.float64)
    n_arr = np.asarray(n, dtype=np.float64)
    p = (k_arr + 0.5) / (n_arr + 1.0)
    return np.asarray(scipy.special.logit(p), dtype=np.float64)


def clip_logit(frac: np.ndarray | pd.Series, eps: float = 1e-3) -> np.ndarray:
    """Clipped logit ``logit(clip(frac, eps, 1 - eps))`` matching the removed ``burst_ml/bml/learners.py`` (git tag ``pre-simplification-2026-11-29``)."""
    p = np.clip(np.asarray(frac, dtype=np.float64), eps, 1.0 - eps)
    return np.asarray(scipy.special.logit(p), dtype=np.float64)


def load_training_labels(path: Path = LABELS_CSV) -> pd.DataFrame:
    """Load the 35 sonicated training targets across Mice 1-6 from ``LABELS_CSV``.

    Returns DataFrame sorted by ``(mouse, target)`` with columns:
    ``mouse, target, k, n, frac, dose, log_dose, y_logit, y_logit_clip``.
    """
    df = pd.read_csv(path)
    df = df[df["n_sonications"] > 0].copy()
    df["mouse"] = df["mouse"].astype(int)
    df["target"] = df["target"].astype(int)
    df = df.sort_values(["mouse", "target"]).reset_index(drop=True)

    k = df["gfp_cells"].astype(int).to_numpy()
    n = df["cells"].astype(int).to_numpy()
    frac = k.astype(np.float64) / n.astype(np.float64)
    dose = df["dose"].astype(np.float64).to_numpy()

    return pd.DataFrame(
        {
            "mouse": df["mouse"].to_numpy(),
            "target": df["target"].to_numpy(),
            "k": k,
            "n": n,
            "frac": frac,
            "dose": dose,
            "log_dose": np.log(dose),
            "y_logit": smoothed_logit(k, n),
            "y_logit_clip": clip_logit(frac),
        }
    )


def center_within_mouse(values: np.ndarray, mouse_ids: np.ndarray) -> np.ndarray:
    """Subtract each mouse's group mean from ``values`` (supports 1D ``(N,)`` or 2D ``(N, P)``)."""
    arr = np.asarray(values, dtype=np.float64)
    mice = np.asarray(mouse_ids)
    if arr.shape[0] != mice.shape[0]:
        raise ValueError(
            f"values length {arr.shape[0]} does not match mouse_ids length {mice.shape[0]}"
        )
    out = arr.copy()
    for m in np.unique(mice):
        mask = mice == m
        out[mask] = arr[mask] - np.mean(arr[mask], axis=0, keepdims=True)
    return out


def variance_decomposition(df: pd.DataFrame | None = None) -> dict[str, float]:
    """Decompose total and within-mouse logit delivery variance on Mice 1-6 (N = 35)."""
    if df is None:
        df = load_training_labels()

    y = df["y_logit_clip"].to_numpy(dtype=np.float64)
    x = df["log_dose"].to_numpy(dtype=np.float64)
    mice = df["mouse"].to_numpy()

    total_var = float(np.var(y, ddof=1))
    y_centered = center_within_mouse(y, mice)
    x_centered = center_within_mouse(x, mice)
    y_mouse_means = y - y_centered

    between_var = float(np.var(y_mouse_means, ddof=1))
    between_mouse_share = between_var / total_var
    within_mouse_share = 1.0 - between_mouse_share

    shared_slope = float(np.dot(x_centered, y_centered) / np.dot(x_centered, x_centered))
    rm_corr = float(
        np.dot(x_centered, y_centered)
        / np.sqrt(np.dot(x_centered, x_centered) * np.dot(y_centered, y_centered))
    )
    within_dose_explained_share = float(rm_corr**2)
    within_residual_unexplained_share = float(1.0 - within_dose_explained_share)

    return {
        "total_var": total_var,
        "between_mouse_share": between_mouse_share,
        "within_mouse_share": within_mouse_share,
        "shared_slope": shared_slope,
        "rm_corr": rm_corr,
        "within_dose_explained_share": within_dose_explained_share,
        "within_residual_unexplained_share": within_residual_unexplained_share,
    }
