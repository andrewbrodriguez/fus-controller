"""Generate clean, matched-size Figure 2 panels for docs/manuscript/figures/.

Reads the committed CSVs from results/histology/slices/ and matches the shared-slope
fit from scripts/mouse_effect.py. Keeps only axis titles, ticks, and mouse color codes
(all statistical annotations belong in the manuscript caption).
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
from scipy.special import logit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import slices_dose_delivery as sdd
import mouse_effect as me

OUT = ROOT / "docs/manuscript/figures"
FIGSIZE = (6.4, 4.8)
MARGINS = dict(left=0.14, right=0.94, top=0.86, bottom=0.15)

# High-contrast 8-class qualitative palette (Okabe-Ito based)
PALETTE_8 = {
    1: "#1b1b1b",  # charcoal
    2: "#d55e00",  # vermilion
    3: "#0072b2",  # strong blue
    4: "#009e73",  # bluish green
    5: "#e69f00",  # amber
    6: "#cc79a7",  # magenta
    7: "#6a3d9a",  # violet
    8: "#56b4e9",  # sky blue
}


def make_pooled(c: pd.DataFrame) -> plt.Figure:
    sdd._style()
    fig, ax = plt.subplots(figsize=FIGSIZE)
    fig.subplots_adjust(**MARGINS)
    sdd._clean(ax)

    # Pooled OLS line across all 48 targets
    slope, intercept = np.polyfit(c.dose, c.gfp_fraction, 1)
    xmax = c.dose.max() * 1.06
    gx = np.array([0.0, xmax])
    ax.plot(gx, intercept + slope * gx, color=sdd.INK_2, linewidth=2.0, alpha=0.75, zorder=2)

    for mouse in sdd.MICE:
        m = c[c.mouse == mouse]
        ax.scatter(
            m.dose, m.gfp_fraction, s=68, color=PALETTE_8[mouse],
            edgecolors=sdd.SURFACE, linewidths=1.3, zorder=3, label=f"M{mouse}",
        )

    ax.set_xlim(-0.1, xmax)
    ax.set_ylim(-0.02, c.gfp_fraction.max() * 1.12)
    ax.set_xticks(np.arange(0, xmax, 0.5))
    ax.yaxis.set_major_formatter(mticker.PercentFormatter(1.0, decimals=0))
    ax.set_xlabel("Acoustic dose (cumulative 2nd harmonic)", fontsize=12, color=sdd.INK, labelpad=6)
    ax.set_ylabel("GFP+ neurons (% of NeuN+)", fontsize=12, color=sdd.INK, labelpad=6)
    ax.tick_params(labelsize=10.5, labelcolor=sdd.INK_2)
    ax.legend(
        loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=4,
        frameon=False, fontsize=9.5, handletextpad=0.25, columnspacing=1.0,
    )
    return fig


def make_within_mouse(s: pd.DataFrame, fit: dict) -> plt.Figure:
    sdd._style()
    fig, ax = plt.subplots(figsize=FIGSIZE)
    fig.subplots_adjust(**MARGINS)
    sdd._clean(ax)

    endpoints = []
    for mouse in sdd.MICE:
        g = s[s.mouse == mouse]
        col = PALETTE_8[mouse]
        gx = np.linspace(g.x.min(), g.x.max(), 50)
        gy = fit["offset"][mouse] + fit["slope"] * gx
        ax.plot(gx, gy, color=col, linewidth=2.0, zorder=2)
        ax.scatter(
            g.x, g.y, s=68, color=col, edgecolors=sdd.SURFACE, linewidths=1.3,
            zorder=3, label=f"M{mouse}",
        )
        endpoints.append((gx[-1], gy[-1], mouse, col))

    # Direct line labels with minimal vertical repulsion for closely spaced lines
    endpoints.sort(key=lambda t: t[1])
    placed_y = []
    min_sep = 0.24
    for x_end, y_end, mouse, col in endpoints:
        y_lab = y_end
        for py in placed_y:
            if abs(y_lab - py) < min_sep:
                y_lab = py + min_sep
        placed_y.append(y_lab)
        ax.annotate(
            f"M{mouse}", (x_end, y_lab), xytext=(5, 0),
            textcoords="offset points", va="center", ha="left",
            fontsize=8.5, fontweight="bold", color=col,
        )

    ax.set_xticks(np.log(me.DOSE_TICKS))
    ax.set_xticklabels([f"{t:g}" for t in me.DOSE_TICKS])
    ax.set_xlim(np.log(0.3), np.log(4.4))
    me._logit_axis(ax, 0.005, 0.85)
    ax.set_xlabel("Acoustic dose (log scale)", fontsize=12, color=sdd.INK, labelpad=6)
    ax.set_ylabel("GFP+ neurons (logit scale)", fontsize=12, color=sdd.INK, labelpad=6)
    ax.tick_params(labelsize=10.5, labelcolor=sdd.INK_2)
    ax.legend(
        loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=4,
        frameon=False, fontsize=9.5, handletextpad=0.25, columnspacing=1.0,
    )
    return fig


def main() -> None:
    c = pd.read_csv(ROOT / "results/histology/slices/cumulative_dose_delivery.csv")
    s = c[c.dose > 0].copy()
    s["x"] = np.log(s.dose)
    s["y"] = logit(s.gfp_fraction)
    fit = me.shared_slope(s)

    OUT.mkdir(parents=True, exist_ok=True)
    for name, fig in (
        ("pooled_gfp_fraction.png", make_pooled(c)),
        ("within_mouse_trend.png", make_within_mouse(s, fit)),
    ):
        fig.savefig(OUT / name, dpi=200)
        plt.close(fig)
        print(f"wrote {(OUT / name).relative_to(ROOT)}")


if __name__ == "__main__":
    main()
