"""Generate split, clean Figure 3 (region_delivery.png) and Appendix dose plot (dose_by_position.png).

Uses the same high-contrast 8-class qualitative palette as Figure 2.
- region_delivery.png: (a) dose-adjusted logit residuals by target, (b) T1 vs T4 anterior striatum.
- dose_by_position.png: cohort-context dose distribution across Mice 2-24 vs imaged Mice 2-8.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import slices_dose_delivery as sdd
from manuscript_fig2 import PALETTE_8

OUT_DIR = ROOT / "docs/manuscript/figures"


def make_region_pair(d: pd.DataFrame) -> plt.Figure:
    sdd._style()
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.8), gridspec_kw={"width_ratios": [1.45, 0.95]})
    fig.subplots_adjust(left=0.085, right=0.98, top=0.82, bottom=0.16, wspace=0.30)
    rng = np.random.default_rng(7)

    # (a) Dose-adjusted delivery by target
    ax = axes[0]
    sdd._clean(ax, "y")
    order = [1, 4, 2, 5, 3, 6]
    xpos = {t: i + (i // 2) * 0.55 for i, t in enumerate(order)}
    ax.axhline(0, color=sdd.AXIS, linewidth=1.1, zorder=1)
    f = d[d.in_fit]
    for t in order:
        v = f[f.target == t]
        jit = rng.uniform(-0.14, 0.14, len(v))
        ax.scatter(
            xpos[t] + jit, v.residual_cells, s=60,
            c=[PALETTE_8[m] for m in v.mouse],
            edgecolors=sdd.SURFACE, linewidths=1.2, zorder=3,
        )
        ax.plot(
            [xpos[t] - 0.28, xpos[t] + 0.28], [v.residual_cells.mean()] * 2,
            color=sdd.INK, linewidth=2.2, solid_capstyle="round", zorder=4,
        )
    ax.set_xticks([xpos[t] for t in order])
    ax.set_xticklabels([f"T{t}" for t in order], fontsize=10.5, color=sdd.INK_2)
    ax.set_xlabel("Target (paired by planned region)", fontsize=11.5, color=sdd.INK, labelpad=6)
    ax.set_ylabel("Dose-adjusted residual (logit)", fontsize=11.5, color=sdd.INK, labelpad=6)
    ax.tick_params(labelsize=10, labelcolor=sdd.INK_2)
    ax.set_title("(a)", loc="left", fontsize=12, fontweight="bold", color=sdd.INK, pad=8)

    # (b) T1 vs T4, raw fraction, one line per mouse
    ax = axes[1]
    sdd._clean(ax, "y")
    for m in sdd.MICE:
        v = d[(d.mouse == m) & d.target.isin([1, 4])].set_index("target")
        if len(v) < 2:
            continue
        hollow = not bool(v.loc[1, "in_fit"])
        col = PALETTE_8[m]
        ax.plot(
            [0, 1], [v.loc[1, "gfp_fraction"], v.loc[4, "gfp_fraction"]],
            color=col, linewidth=2.0, linestyle="--" if hollow else "-", zorder=2,
        )
        for x, t in ((0, 1), (1, 4)):
            ax.scatter(
                x, v.loc[t, "gfp_fraction"], s=64, zorder=3, linewidths=1.6,
                facecolors=sdd.SURFACE if hollow else col, edgecolors=col,
            )
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["T1", "T4"], fontsize=10.5, color=sdd.INK_2)
    ax.set_xlim(-0.28, 1.28)
    ax.yaxis.set_major_formatter(mticker.PercentFormatter(1.0, decimals=0))
    ax.set_xlabel("Anterior striatum", fontsize=11.5, color=sdd.INK, labelpad=6)
    ax.set_ylabel("GFP+ neurons (%)", fontsize=11.5, color=sdd.INK, labelpad=6)
    ax.tick_params(labelsize=10, labelcolor=sdd.INK_2)
    ax.set_title("(b)", loc="left", fontsize=12, fontweight="bold", color=sdd.INK, pad=8)

    handles = [
        plt.Line2D([], [], marker="o", linestyle="", markersize=7.5, color=PALETTE_8[m],
                   markeredgecolor=sdd.SURFACE, label=f"M{m}")
        for m in sdd.MICE
    ]
    fig.legend(
        handles=handles, loc="upper center", bbox_to_anchor=(0.52, 0.99),
        ncol=8, frameon=False, fontsize=9.5, handletextpad=0.25, columnspacing=1.0,
    )
    return fig


def make_dose_by_position(rec: pd.DataFrame) -> plt.Figure:
    sdd._style()
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    fig.subplots_adjust(left=0.14, right=0.97, top=0.84, bottom=0.16)
    sdd._clean(ax, "y")
    rng = np.random.default_rng(7)

    for p in range(1, 7):
        v = rec[rec.position == p]
        ax.scatter(
            p + rng.uniform(-0.14, 0.14, len(v)), v.cum_h2, s=22,
            color=sdd.GRID, edgecolors=sdd.MUTED, linewidths=0.5, zorder=2,
        )
        ax.plot([p - 0.28, p + 0.28], [v.cum_h2.mean()] * 2, color=sdd.MUTED, linewidth=2.0, zorder=3)
        im = v[v.mouse.isin([m for m in sdd.MICE if m >= 2])]
        ax.scatter(
            [p + 0.30] * len(im), im.cum_h2, s=46,
            c=[PALETTE_8[m] for m in im.mouse],
            edgecolors=sdd.SURFACE, linewidths=1.0, zorder=4,
        )
    ax.set_xticks(range(1, 7))
    ax.set_xticklabels([f"T{p}" for p in range(1, 7)], fontsize=10, color=sdd.INK_2)
    ax.set_xlabel("Target position", fontsize=11.5, color=sdd.INK, labelpad=6)
    ax.set_ylabel("Acoustic dose (cumulative 2nd harmonic)", fontsize=11.5, color=sdd.INK, labelpad=6)
    ax.tick_params(labelsize=9.5, labelcolor=sdd.INK_2)

    handles = [
        plt.Line2D([], [], marker="o", linestyle="", markersize=7, color=PALETTE_8[m],
                   markeredgecolor=sdd.SURFACE, label=f"M{m}")
        for m in sdd.MICE if m >= 2
    ] + [
        plt.Line2D([], [], marker="o", linestyle="", markersize=6, color=sdd.GRID,
                   markeredgecolor=sdd.MUTED, label="M2–M24")
    ]
    ax.legend(
        handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.02),
        ncol=4, frameon=False, fontsize=9, handletextpad=0.25, columnspacing=0.9,
    )
    return fig


def main() -> None:
    d = pd.read_csv(ROOT / "results/histology/region/region_delivery.csv")
    rec = pd.read_csv(ROOT / "results/acoustic_eda/recordings.csv")
    rec = rec[rec.mouse >= 2]

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for name, fig in (
        ("region_delivery.png", make_region_pair(d)),
        ("dose_by_position.png", make_dose_by_position(rec)),
    ):
        fig.savefig(OUT_DIR / name, dpi=200)
        plt.close(fig)
        print(f"wrote {(OUT_DIR / name).relative_to(ROOT)}")


if __name__ == "__main__":
    main()
