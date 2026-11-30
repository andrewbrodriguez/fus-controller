"""Decomposed Trajectory-Residual Model for FUS-BBB AAV Delivery (final_model).

Divided into 5 pieces matching ``final_model/SPEC.md``:
1. ``contracts.py``          -- Piece 1: Data contracts, recording mapping, variance decomposition
2. ``features.py``           -- Piece 2: Full-trajectory feature extraction (z1..z6, u1..u2) across 24 mice
3. ``dose_and_animal.py``    -- Piece 3: Stage 1 concave saturating dose curve & Stage 2 animal calibration
4. ``trajectory_learner.py`` -- Piece 4: Stage 3 within-mouse demeaned trajectory learners (T-Ridge, T-Gate, Beta-Binomial predictive integration)
5. ``evaluate.py``           -- Piece 5: 6-fold LOAO ablation ladder on Mice 1-6 & frozen Mice 7-8 predictions
"""

from __future__ import annotations

from pathlib import Path

PACKAGE_DIR = Path(__file__).resolve().parent
ROOT = PACKAGE_DIR.parent

LABELS_CSV = ROOT / "results/histology/slices/cumulative_dose_delivery.csv"
BURSTS_CSV = ROOT / "burst_ml/cache/bursts.csv"
CACHE_RECORDINGS_CSV = ROOT / "burst_ml/cache/recordings.csv"
EDA_RECORDINGS_CSV = ROOT / "results/acoustic_eda/recordings.csv"
EDA_BURSTS_CSV = ROOT / "data/processed/acoustic/bursts.csv"
RESULTS_DIR = PACKAGE_DIR / "results"

Z_COLS = (
    "z1_suscept",
    "z2_trans",
    "z3_decay",
    "z4_ramp_cap",
    "z5_bb_tail",
    "z6_ultra_tail",
)

DZ_COLS = (
    "dz1_suscept",
    "dz2_trans",
    "dz3_decay",
    "dz4_ramp_cap",
    "dz5_bb_tail",
    "dz6_ultra_tail",
)

COMOD_COLS = (
    "z7_hh_wb_corr",
    "z8_wb_on_hh_slope",
)

DCOMOD_COLS = (
    "dz7_hh_wb_corr",
    "dz8_wb_on_hh_slope",
)

U_COLS = (
    "u1_ref_log_dose",
    "u2_animal_suscept",
)

U_TRACK_COL = "u3_mean_hh_rel"
