"""Generate clean Figure 1a (mouse01-example.png) for docs/manuscript/figures/.

Carries only the horizontal brain section composite (NeuN + anti-GFP), Target 1
and Target 3 ROI outlines, orientation arrow, and 1 mm scale bar — no slide title
or grey 'Not sonicated' placeholder box.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import mouse01_example_figure as m1

OUT = ROOT / "docs/manuscript/figures/mouse01-example.png"


def main() -> None:
    data, um, rois = m1.load()
    neun, gfp = data["CY5"], data["TRITC"]

    f = m1.OVERVIEW_BIN
    small_neun = m1.block_mean(neun, f)
    small_gfp = m1.block_mean(gfp, f)
    img = m1.composite(small_neun, small_gfp, np.percentile(small_gfp, [60, 99.5]))
    h, w = small_neun.shape

    fig, ax = plt.subplots(figsize=(5.6, 5.6 * h / w), facecolor="#ffffff")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    ax.imshow(img)

    for slot, text, ls in ((1, "T1 (sonicated)", "-"), (3, "T3 (control)", "--")):
        r = rois.loc[slot]
        cx, cy, rad = (r.col + 0.5) / f - 0.5, (r.row + 0.5) / f - 0.5, r.radius_px / f
        ax.add_patch(Circle((cx, cy), rad, fill=False, ec="white", lw=2.2, ls=ls))
        if slot == 1:
            where = dict(xy=(cx, cy - rad), xytext=(0, 6), ha="center", va="bottom")
        else:
            where = dict(xy=(cx + rad, cy), xytext=(8, 0), ha="left", va="center")
        ax.annotate(
            text, textcoords="offset points", color="white", fontsize=11,
            weight="bold", path_effects=m1.HALO, **where,
        )

    bar_px = 1000 / (um * f)  # 1 mm
    ax.plot([w * 0.06, w * 0.06 + bar_px], [h * 0.94] * 2, color="white", lw=3)
    ax.text(
        w * 0.06 + bar_px / 2, h * 0.92, "1 mm", color="white",
        ha="center", va="bottom", fontsize=10.5, path_effects=m1.HALO,
    )
    ax.text(
        w * 0.06, h * 0.05, "← anterior", color="white",
        fontsize=10.5, va="top", path_effects=m1.HALO,
    )
    ax.axis("off")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=180, facecolor="#ffffff")
    plt.close(fig)
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
