"""Pipeline A with plain template circles, for the external test on Mice 7-8.

burst_ml/plan_external.md ("How Mice 7-8 are measured", item 2) asked for pipeline A re-measured
with ``fus.histology measure --template-only`` -- circles from the orientation clicks that cannot
be pulled onto the GFP -- to be reported beside the score. It was not run with the score
(2026-11-29 17:37); this runs it afterwards and the plan's Deviations section says so.

The statistic was fixed before the first run (2026-11-29): a target's pixel delivery is its mean
TRITC (anti-GFP) coverage over the mouse's kept sections; per mouse, Spearman rho of that against
dose for each placement (the finetuned zones that were scored, and template circles), and the
per-ROI change in coverage between the two. Pipeline B (the scored outcome) is not re-run.

    .venv/bin/python scripts/external_template_sensitivity.py

Measures into ``results/histology/mouse0N_template_only_slots.csv`` and writes
``burst_ml/results/external_m7_m8/template_only_{targets,summary,contrasts}.csv``. Only kept
sections are measured: an excluded section has no clicks to place a template from.

**Post hoc, added after the first run** (the per-target table showed Mouse 8 T4 moving most):
``template_only_contrasts.csv`` repeats the plan's S3 contrast on pixel coverage instead of
neuron fractions, for each placement, at a few slopes. It is descriptive, not a registered
question: it asks only whether the direction of S3 depends on the hand-finetuned zones.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from fus import histology, orientation

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results/histology"
OUT = ROOT / "burst_ml/results/external_m7_m8"
SHEET = ROOT / "data/section_orientation.csv"
MICE = (7, 8)

#: plan_external.md, secondary 3: (lower, higher) as predicted from Mice 1-6.
PAIRS = {"T1 vs T4 (anterior striatum, right vs left)": (1, 4),
         "T6 vs T3 (thalamus, left vs right)": (6, 3)}
#: logit per log dose: 1.2 is results/histology/region's pixel slope, 1.5 its cell slope
SLOPES = (1.0, 1.2, 1.5)


def kept_sections(mouse: int, sheet: dict) -> list[Path]:
    ds4 = ROOT / f"data/processed/histology/Mouse_{mouse:02d}/ds4"
    return [p for p in sorted(ds4.glob("*.ome.tif"))
            if not sheet[(mouse, orientation.section_name(p))].exclude]


def measure_template_only(mouse: int, paths: list[Path]) -> Path:
    out = RES / f"mouse{mouse:02d}_template_only_slots.csv"
    cmd = [sys.executable, "-m", "fus.histology", "measure", *map(str, paths),
           "--orientation", str(SHEET), "--template-only", "--csv", str(out)]
    subprocess.run(cmd, check=True, cwd=ROOT)
    return out


def tritc_by_target(path: Path, mouse: int, sheet: dict) -> pd.Series:
    """TRITC pixel coverage indexed by (section, target). Template-placed rows leave ``target``
    blank, so it is mapped from the slot with the notch click, as scripts/slices_dose_delivery.py
    does (the finetuned file's own ``target`` column is checked against the same mapping)."""
    plus_x = orientation.plus_x_side(sheet)
    d = pd.read_csv(path)
    if "target" not in d.columns:  # a --template-only run writes no target column at all
        d["target"] = np.nan
    d = d[d.channel == "TRITC"][["section", "slot", "target", "coverage"]].copy()
    mapped = [histology.slot_to_target(int(s), orientation.is_mirrored(sheet[(mouse, n)], plus_x))
              for s, n in zip(d.slot, d.section)]
    have = d.target.notna()
    if (d.loc[have, "target"].astype(int).to_numpy() != np.array(mapped)[have.to_numpy()]).any():
        raise SystemExit(f"{path.name}: the notch-click slot -> target map disagrees with the file")
    d["target"] = mapped
    return d.set_index(["section", "target"]).coverage


def logit(p: float) -> float:
    return float(np.log(p / (1 - p)))


def contrasts(per_target: pd.DataFrame, mouse: int) -> list[dict]:
    """logit(hi) - logit(lo) - beta * (log d_hi - log d_lo) on pixel coverage, per placement.
    Positive means the pair is ordered as predicted. ``per_target`` is indexed by target."""
    rows = []
    for name, (lo, hi) in PAIRS.items():
        a, b = per_target.loc[lo], per_target.loc[hi]
        for placement in ("finetuned", "template_only"):
            for beta in SLOPES:
                rows.append({"mouse": mouse, "pair": name, "placement": placement, "beta1": beta,
                             "adjusted_logit_diff": logit(b[placement]) - logit(a[placement])
                             - beta * float(np.log(b.dose / a.dose))})
    return rows


def main() -> None:
    sheet = orientation.read_sheet()
    doses = pd.read_csv(RES / "slices/doses.csv").set_index(["mouse", "target"]).dose
    targets, summary, contrast_rows = [], [], []
    for mouse in MICE:
        paths = kept_sections(mouse, sheet)
        template_csv = measure_template_only(mouse, paths)
        cov = pd.concat({"finetuned": tritc_by_target(RES / f"mouse{mouse:02d}_template_slots.csv",
                                                      mouse, sheet),
                         "template_only": tritc_by_target(template_csv, mouse, sheet)}, axis=1)
        per_target = cov.groupby(level="target").mean()
        per_target.insert(0, "dose", [doses[(mouse, t)] for t in per_target.index])
        contrast_rows += contrasts(per_target, mouse)
        per_target.insert(0, "mouse", mouse)
        targets.append(per_target.reset_index())

        change = (cov.template_only - cov.finetuned).abs()
        rho = {k: stats.spearmanr(per_target.dose, per_target[k]).statistic
               for k in ("finetuned", "template_only")}
        summary.append({
            "mouse": mouse, "sections": len(paths),
            "rho_finetuned": rho["finetuned"], "rho_template_only": rho["template_only"],
            "rank_agreement": stats.spearmanr(per_target.finetuned, per_target.template_only).statistic,
            "median_abs_roi_change": change.median(), "p90_abs_roi_change": change.quantile(0.9),
            "max_abs_roi_change": change.max(),
        })
    pd.concat(targets).round(4).to_csv(OUT / "template_only_targets.csv", index=False)
    s = pd.DataFrame(summary).round(3)
    s.to_csv(OUT / "template_only_summary.csv", index=False)
    print(s.to_string(index=False))
    c = pd.DataFrame(contrast_rows).round(3)
    c.to_csv(OUT / "template_only_contrasts.csv", index=False)
    print()
    print(c.pivot_table(index=["mouse", "pair", "placement"], columns="beta1",
                        values="adjusted_logit_diff").to_string())


if __name__ == "__main__":
    main()
