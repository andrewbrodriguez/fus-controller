"""Piece 2: Trajectory Feature Extraction from the Full Sonication Record.

Reduces each target's variable-length sonication burst sequence across all 24 mice
(143 sonicated targets from 145 recordings) into 6 physically interpretable trajectory
descriptors ``z1..z6`` and 2 animal-level acoustic calibration covariates ``u1..u2``.
All standardization constants are computed label-free across all 24 mice, and
within-mouse centered trajectory descriptors ``dz1..dz6`` are computed per animal.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import (
    BURSTS_CSV,
    CACHE_RECORDINGS_CSV,
    COMOD_COLS,
    DCOMOD_COLS,
    DZ_COLS,
    EDA_BURSTS_CSV,
    EDA_RECORDINGS_CSV,
    RESULTS_DIR,
    U_COLS,
    U_TRACK_COL,
    Z_COLS,
)

EPS = 1e-12
VOLT_ACTIVE_THRESHOLD = 0.005
VOLT_CAP = 0.125

#: Mouse 1 is the exception to TargetN = position N (lab, 2026-09-18; recording timestamps).
#: Position 3 was never sonicated (the control) and has no recordings.
MOUSE1_RECORDINGS: dict[int, list[str]] = {
    1: ["Target1", "Target2", "Target3"],
    2: ["Target2_Repeat"],
    4: ["Target4"],
    5: ["Target5"],
    6: ["Target6"],
}


def recordings_for(mouse: int, target: int) -> list[str]:
    """Return recording names fired at ``target`` of ``mouse``, in firing order."""
    if mouse == 1:
        return list(MOUSE1_RECORDINGS.get(target, []))
    if mouse == 17 and target == 6:
        return ["Target5Repeat"]
    if 1 <= target <= 6:
        return [f"Target{target}"]
    return []


def all_sonicated_targets() -> list[tuple[int, int]]:
    """Return the 143 ``(mouse, target)`` pairs with sonication recordings across Mice 1..24."""
    pairs: list[tuple[int, int]] = []
    for mouse in range(1, 25):
        for target in range(1, 7):
            if recordings_for(mouse, target):
                pairs.append((mouse, target))
    return pairs


def _ols_slope(x: np.ndarray, y: np.ndarray) -> float:
    """Return simple OLS slope of ``y`` on ``x`` (0.0 if ``x`` has zero variance)."""
    if len(x) < 2:
        return 0.0
    x_mean = float(np.mean(x))
    y_mean = float(np.mean(y))
    dx = x - x_mean
    denom = float(np.dot(dx, dx))
    if denom <= EPS:
        return 0.0
    return float(np.dot(dx, y - y_mean) / denom)


def extract_raw_target_features(
    bursts_df: pd.DataFrame | None = None,
    rec_df: pd.DataFrame | None = None,
    eda_bursts_df: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Compute raw trajectory features ``z1..z6``, harmonic-wideband co-modulation
    features ``z7..z8``, and dose for all 143 sonicated targets.
    """
    if bursts_df is None:
        bursts_df = pd.read_csv(BURSTS_CSV)
    if rec_df is None:
        rec_df = pd.read_csv(CACHE_RECORDINGS_CSV)
    if eda_bursts_df is None and EDA_BURSTS_CSV.exists():
        eda_bursts_df = pd.read_csv(EDA_BURSTS_CSV)

    bursts_df = bursts_df.copy()
    bursts_df["mouse"] = bursts_df["mouse"].astype(int)
    bursts_df["t"] = bursts_df["t"].astype(int)

    if eda_bursts_df is not None:
        eda_bursts_df = eda_bursts_df.copy()
        eda_bursts_df["mouse"] = eda_bursts_df["mouse"].astype(int)

    rec_df = rec_df.copy()
    rec_df["mouse"] = rec_df["mouse"].astype(int)
    dose_lookup: dict[tuple[int, str], float] = {
        (int(r["mouse"]), str(r["recording"])): float(r["dose"])
        for _, r in rec_df.iterrows()
    }

    rows: list[dict[str, float | int]] = []
    for mouse, target in all_sonicated_targets():
        recs = recordings_for(mouse, target)
        chunk_list: list[pd.DataFrame] = []
        eda_chunk_list: list[pd.DataFrame] = []
        tau_parts: list[np.ndarray] = []
        total_dose = 0.0

        for rec in recs:
            sub = bursts_df[
                (bursts_df["mouse"] == mouse) & (bursts_df["recording"] == rec)
            ].sort_values("t")
            if sub.empty:
                raise KeyError(f"Missing burst rows for mouse={mouse}, recording={rec}")
            n_rec = len(sub)
            denom = max(n_rec - 1, 1)
            tau_rec = sub["t"].to_numpy(dtype=float) / float(denom)
            chunk_list.append(sub)
            tau_parts.append(tau_rec)
            if eda_bursts_df is not None:
                sub_e = eda_bursts_df[
                    (eda_bursts_df["mouse"] == mouse)
                    & (eda_bursts_df["recording"] == rec)
                    & (~eda_bursts_df["baseline"])
                ].sort_values("burst")
                if not sub_e.empty:
                    eda_chunk_list.append(sub_e)
            if (mouse, rec) not in dose_lookup:
                raise KeyError(f"Missing dose entry for mouse={mouse}, recording={rec}")
            total_dose += dose_lookup[(mouse, rec)]

        cat = pd.concat(chunk_list, ignore_index=True)
        tau = np.concatenate(tau_parts)

        volt = cat["volt"].to_numpy(dtype=float)
        h2 = cat["h2"].to_numpy(dtype=float)
        wb_bml = cat["wb"].to_numpy(dtype=float)
        f0 = cat["f0"].to_numpy(dtype=float)
        bb = cat["bb"].to_numpy(dtype=float)
        sub_band = cat["sub"].to_numpy(dtype=float)
        ultra = cat["ultra"].to_numpy(dtype=float)

        on = volt > VOLT_ACTIVE_THRESHOLD
        if not np.any(on):
            on = volt > 0.0

        volt_on = volt[on]
        h2_on = np.clip(h2[on], EPS, None)
        f0_on = np.clip(f0[on], EPS, None)
        tau_on = tau[on]

        log_h2_eff = np.log(np.sqrt(h2_on) / volt_on)
        log_f0_eff = np.log(np.sqrt(f0_on) / volt_on)

        z1_suscept = float(np.median(log_h2_eff))
        z2_trans = float(np.median(log_f0_eff))
        z3_decay = _ols_slope(tau_on, log_h2_eff)
        z4_ramp_cap = float(np.mean((volt_on / VOLT_CAP) ** 2))
        z5_bb_tail = float(np.percentile(np.log(np.clip(bb, EPS, None)), 95))
        z6_ultra_tail = float(
            np.percentile(np.log(np.clip(ultra + sub_band, EPS, None)), 95)
        )

        if eda_chunk_list:
            cat_e = pd.concat(eda_chunk_list, ignore_index=True)
            hh_arr = cat_e["hh"].to_numpy(dtype=float)
            wb_arr = cat_e["wb"].to_numpy(dtype=float)
        else:
            hh_arr = np.log(np.clip(h2, EPS, None))
            wb_arr = np.log(np.clip(wb_bml, EPS, None))

        if len(hh_arr) > 2 and np.std(hh_arr) > EPS and np.std(wb_arr) > EPS:
            z7_hh_wb_corr = float(np.corrcoef(hh_arr, wb_arr)[0, 1])
            z8_wb_on_hh_slope = float(np.cov(hh_arr, wb_arr)[0, 1] / (np.var(hh_arr) + EPS))
        else:
            z7_hh_wb_corr = 0.0
            z8_wb_on_hh_slope = 0.0

        rows.append(
            {
                "mouse": int(mouse),
                "target": int(target),
                "n_sonications": len(recs),
                "n_bursts": int(len(cat)),
                "n_active_bursts": int(np.sum(on)),
                "dose": float(total_dose),
                "log_dose": float(np.log(total_dose)),
                "z1_suscept": z1_suscept,
                "z2_trans": z2_trans,
                "z3_decay": z3_decay,
                "z4_ramp_cap": z4_ramp_cap,
                "z5_bb_tail": z5_bb_tail,
                "z6_ultra_tail": z6_ultra_tail,
                "z7_hh_wb_corr": z7_hh_wb_corr,
                "z8_wb_on_hh_slope": z8_wb_on_hh_slope,
            }
        )

    return pd.DataFrame(rows).sort_values(["mouse", "target"]).reset_index(drop=True)


def extract_raw_animal_features(
    raw_target_df: pd.DataFrame,
    eda_rec_df: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Compute animal-level acoustic calibration features ``u1..u2`` for all 24 mice.

    Parameters
    ----------
    raw_target_df : pd.DataFrame
        Output of :func:`extract_raw_target_features` (with raw ``z1_suscept``).
    eda_rec_df : pd.DataFrame | None
        Per-recording metadata from ``EDA_RECORDINGS_CSV``.

    Returns
    -------
    pd.DataFrame
        24 rows sorted by ``mouse`` with columns:
        ``mouse, ref_recording, ref_position, u1_ref_log_dose, u2_animal_suscept``.
    """
    if eda_rec_df is None:
        eda_rec_df = pd.read_csv(EDA_RECORDINGS_CSV)

    eda = eda_rec_df.copy()
    eda["mouse"] = eda["mouse"].astype(int)
    eda["programmed"] = eda["programmed"].astype(int)
    eda["order"] = eda["order"].astype(int)

    ref_mask = (
        (eda["programmed"] == 120)
        & np.isclose(eda["goal_lo"].to_numpy(dtype=float), 0.7)
        & np.isclose(eda["goal_hi"].to_numpy(dtype=float), 0.8)
    )
    ref_candidates = eda[ref_mask].sort_values(["mouse", "order"])

    z1_col = (
        "raw_z1_suscept"
        if "raw_z1_suscept" in raw_target_df.columns
        else "z1_suscept"
    )
    suscept_by_mouse = (
        raw_target_df.groupby("mouse")[z1_col].mean().to_dict()
    )

    hh_rel_by_mouse = eda.groupby("mouse")["hh_rel"].mean().to_dict() if "hh_rel" in eda.columns else {}

    rows: list[dict[str, float | int | str]] = []
    for mouse in range(1, 25):
        m_refs = ref_candidates[ref_candidates["mouse"] == mouse]
        if m_refs.empty:
            raise ValueError(f"No reference recording (120 bursts @ 0.75) for mouse={mouse}")
        first_ref = m_refs.iloc[0]
        cum_h2 = float(first_ref["cum_h2"])
        if mouse not in suscept_by_mouse:
            raise ValueError(f"Missing target rows for mouse={mouse}")
        rows.append(
            {
                "mouse": int(mouse),
                "ref_recording": str(first_ref["recording"]),
                "ref_position": int(first_ref["position"]),
                "u1_ref_log_dose": float(np.log(cum_h2)),
                "u2_animal_suscept": float(suscept_by_mouse[mouse]),
                "u3_mean_hh_rel": float(hh_rel_by_mouse.get(mouse, 0.85)),
            }
        )

    return pd.DataFrame(rows).sort_values("mouse").reset_index(drop=True)


def build_feature_table(save_csv: bool = True) -> tuple[pd.DataFrame, dict]:
    """Build the standardized 143-row trajectory and animal feature table across all 24 mice.

    Standardization constants ``(mu_z, sd_z)`` are computed label-free across all 143 targets
    with ``ddof=0``, and ``(mu_u, sd_u)`` are computed label-free across all 24 mice with
    ``ddof=0``. Within-mouse demeaned features ``DZ_COLS`` are computed from the standardized
    ``Z_COLS`` inside each mouse.

    Parameters
    ----------
    save_csv : bool
        If True, save the resulting table to ``RESULTS_DIR / "all_mice_trajectory_features.csv"``.

    Returns
    -------
    tuple[pd.DataFrame, dict]
        ``(df, stats_dict)`` where ``df`` has 143 rows and ``stats_dict`` holds standardization
        means and standard deviations.
    """
    raw_targets = extract_raw_target_features()
    raw_animals = extract_raw_animal_features(raw_targets)

    stats: dict[str, dict[str, float]] = {
        "mu_z": {},
        "sd_z": {},
        "mu_u": {},
        "sd_u": {},
    }

    targets_df = raw_targets.copy()
    for col in (*Z_COLS, *COMOD_COLS):
        if col not in targets_df.columns:
            continue
        raw_vals = targets_df[col].to_numpy(dtype=float)
        mu = float(np.mean(raw_vals))
        sd = float(np.std(raw_vals, ddof=0))
        stats["mu_z"][col] = mu
        stats["sd_z"][col] = sd
        targets_df[f"raw_{col}"] = raw_vals
        targets_df[col] = (raw_vals - mu) / max(sd, EPS)

    animals_df = raw_animals.copy()
    for col in (*U_COLS, U_TRACK_COL):
        if col not in animals_df.columns:
            continue
        raw_vals = animals_df[col].to_numpy(dtype=float)
        mu = float(np.mean(raw_vals))
        sd = float(np.std(raw_vals, ddof=0))
        stats["mu_u"][col] = mu
        stats["sd_u"][col] = sd
        animals_df[f"raw_{col}"] = raw_vals
        animals_df[col] = (raw_vals - mu) / max(sd, EPS)

    df = targets_df.merge(animals_df, on="mouse", how="left", validate="many_to_one")
    df = df.sort_values(["mouse", "target"]).reset_index(drop=True)

    for z_col, dz_col in zip((*Z_COLS, *COMOD_COLS), (*DZ_COLS, *DCOMOD_COLS)):
        if z_col in df.columns:
            mouse_means = df.groupby("mouse")[z_col].transform("mean")
            df[dz_col] = df[z_col] - mouse_means

    if save_csv:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        out_path = RESULTS_DIR / "all_mice_trajectory_features.csv"
        df.to_csv(out_path, index=False)

    return df, stats


def main() -> None:
    """CLI entry point to extract, standardize, save, and summarize trajectory features."""
    df, stats = build_feature_table(save_csv=True)
    out_path = RESULTS_DIR / "all_mice_trajectory_features.csv"
    print(f"Saved {len(df)} target rows across {df['mouse'].nunique()} mice to {out_path}")
    print("\nLabel-free Z_COLS standardization (143 targets, ddof=0):")
    for col in Z_COLS:
        print(
            f"  {col:<15s} raw_mu={stats['mu_z'][col]:+8.4f}  raw_sd={stats['sd_z'][col]:7.4f}"
        )
    print("\nLabel-free U_COLS standardization (24 mice, ddof=0):")
    for col in U_COLS:
        print(
            f"  {col:<18s} raw_mu={stats['mu_u'][col]:+8.4f}  raw_sd={stats['sd_u'][col]:7.4f}"
        )
    print("\nReference recordings for Mice 1-8:")
    m1_8 = (
        df[df["mouse"] <= 8][
            ["mouse", "ref_recording", "ref_position", "raw_u1_ref_log_dose", "u1_ref_log_dose"]
        ]
        .drop_duplicates("mouse")
        .sort_values("mouse")
    )
    for _, row in m1_8.iterrows():
        print(
            f"  Mouse {int(row['mouse']):2d}: {row['ref_recording']:<14s} "
            f"(pos T{int(row['ref_position'])})  "
            f"log_dose={row['raw_u1_ref_log_dose']:+.4f}  "
            f"z={row['u1_ref_log_dose']:+.4f}"
        )


if __name__ == "__main__":
    main()
