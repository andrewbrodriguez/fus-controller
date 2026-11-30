# Mouse 1 — how the dose vs delivery plots were made

**Status:** exploratory, 2026-09-16; mapping and channel confirmed by the lab on
2026-09-18; re-run with the 1.0 mm ROI radius on 2026-09-30. One animal. The remaining steps rest on assumptions marked **[A#]** and
collected in [Assumptions](#assumptions).

This document follows the chain from raw files to the two plots below: acoustic dose per
target on one side, measured AAV delivery per target on the other, then joined and
plotted.

---

## Contents

- [The result](#the-result)
- [Pipeline at a glance](#pipeline-at-a-glance)
- [Step 1 — acoustic dose per recording](#step-1--acoustic-dose-per-recording)
- [Step 2 — AAV delivery per target](#step-2--aav-delivery-per-target)
- [Step 3 — joining dose to delivery](#step-3--joining-dose-to-delivery)
- [Step 4 — the plots](#step-4--the-plots)
- [Assumptions](#assumptions)
- [What this does and doesn't show](#what-this-does-and-doesnt-show)
- [Reproduce](#reproduce)

---

## The result

Mouse 1 is plotted with the other animals in `results/histology/slices/cumulative.png` and
`cumulative_pooled.png`; the per-target numbers are in `results/histology/mouse01_dose_vs_coverage.csv`.

| | Value |
|---|---|
| Pearson r (6 targets) | **0.85** (p = 0.03) |
| Spearman ρ (6 targets) | 0.71 (p = 0.11) |
| Pearson r without the no-FUS control (5 targets) | 0.71 (p = 0.18) |
| Pearson r, single-sonication targets only (2, 4, 5, 6) | **0.12** (p = 0.88) |
| Least-squares fit | coverage = 0.040 + 0.255 × dose, R² = 0.72 |

**Two points produce almost all of the correlation:** the no-FUS control at (0, 0) and
target 1, which got three sonications. Among the four targets that got one sonication
each, delivery does not rise with dose. See
[What this does and doesn't show](#what-this-does-and-doesnt-show).

---

## Pipeline at a glance

```
 Acoustic side                                 Tissue side
 ─────────────                                 ───────────
 Mouse_Cntr_01_Target*.mat  (7 files)          Mouse_01/Image.vsi  (5 sections)
        │                                             │
        │ fus.extract                                  │ QuPath convert-ome (4x)
        ▼                                             ▼
 cumulative 2nd harmonic                       tissue mask · background removal
 per recording                                 GFP+ threshold · target circles
        │                                             │
        │                                             ▼
        │                                      coverage per slot, per section
        │                                             │ orientation [A1, A2]
        │                                             ▼
        │                                      coverage per target (mean of 4 sections)
        │                                             │
        └──────────────┬──────────────────────────────┘
                       │ recording → target mapping  [A4, A5, A6]
                       ▼
          one row per target: dose, delivery
                       │
                       ▼
          scripts/mouse01_dose_vs_coverage.py → the plots
```

| Input | What it provides |
|---|---|
| `Mouse_Cntr_01_Target*.mat` in `data/acoustic/US_Data.zip` | Per-burst emission spectra and controller state for each sonication |
| `data/histology/Mouse_01/Image.vsi` | Whole-slide fluorescence scan: 5 sections, 4 channels, 0.325 µm/px |
| `data/histology/Mouse_01_AAV_Images.pptx` | The lab's target diagram, plus burst count and goal written next to each target position |
| `data/Mouse_Controller_Data.xlsx` | Per-sonication summary, including a `Brain Region` column |

---

## Step 1 — acoustic dose per recording

Each `.mat` file goes through [`fus.extract`](../src/fus/extract.py), the Python port of
the lab's `nt_ExtractHarmonicData.m` (see [acoustic-extraction.md](acoustic-extraction.md)).
Per burst, it measures the peak and area of the second-harmonic signal at 1.674 MHz,
divides by the pre-microbubble baseline, and sums over the run.

Two dose measures come out of this:

- **Measured dose:** cumulative 2nd-harmonic area in spreadsheet units (÷ 10⁴). This
  matches the `Cumulative 2nd Harmonic` column of the spreadsheet exactly for every
  Mouse 1 file.
- **Prescribed dose:** stored bursts × harmonic goal, which is how the README defines
  the controller's dose.

| Recording | Programmed bursts | Stored bursts | Goal | Measured dose | Interlock fired |
|---|---|---|---|---|---|
| Target1 | 120 | 135 | 0.75 | 0.9462 | |
| Target2 | 60 | 75 | 0.85 | 0.5658 | |
| Target2_Repeat | 45 | 60 | 1.05 | 1.1015 | |
| Target3 | 240 | 255 | 0.55 | 0.9293 | |
| Target4 | 90 | 105 | 0.95 | 1.3457 | yes |
| Target5 | 60 | 75 | 0.85 | 0.9466 | |
| Target6 | 240 | 255 | 0.55 | 1.3164 | |

"Interlock fired" means the wideband safety cutoff lowered the harmonic goal partway
through the run, so Target4 got less than its prescribed exposure.

---

## Step 2 — AAV delivery per target

Full method and parameters: [histology-pipeline.md](histology-pipeline.md). Code:
[`src/fus/histology.py`](../src/fus/histology.py).

### 2a. Export

QuPath 0.7 writes each section of the `.vsi` as an OME-TIFF at 4× reduced resolution
(1.3 µm/px), about 20 s per section.

### 2b. Geometry: where the targets are

Every recording stores the same six-target plan (`posx.xyz`, in mm). The deck draws it
on the axial panel of the lab's MRI planning viewer:

![Axial MRI planning image with the six target circles from the slide deck](figures/plan-axial-overlay.png)

*The circles and numbers are placed from the positions of the shapes on slide 2 of
`Mouse_01_AAV_Images.pptx`.*

The circle positions match the plan table at one common scale on both axes, to within
0.07 mm. So `x` is left–right, `y` is front–back (front at the top), and all six
targets are at the same depth (z = 0).

The Mouse_01 sections are **horizontal**: each contains both hippocampi and the
cerebellum, with the front of the brain toward the image left. A section at the target
depth therefore crosses all six targets.

### 2c. Measuring GFP

For each section:

1. **Tissue mask.** Otsu threshold on log(CY5) + log(TRITC). DAPI is not used because
   haze makes the glass beside some sections as bright as tissue.
2. **Background removal.** A smooth local background (σ = 1 mm, with bright spots left
   out of the estimate) is subtracted from each GFP channel, because background
   brightness differs between brain regions.
3. **GFP+ pixels.** Background-subtracted signal above 5× the pixel noise SD.
   Coverage is also computed at 4× and 6× as a sensitivity check.

### 2d. Placing a circle on each target

The six targets form a fixed pattern, so the code fits that pattern (rotation, position,
shrinkage) to the GFP spots. **Each target's circle comes from a fit to the other five
targets**, so a target's own GFP cannot pull its circle onto itself. An empty target is
then measured where the rest of the pattern says it should be. Each circle has a
radius of 1.0 mm — half the ~2 mm lateral focal spot — scaled by the fitted shrinkage.

Coverage is the fraction of tissue pixels inside the circle that are GFP+.

### 2e. All five sections

![Five sections side by side, each with its fitted target circles](figures/histology-sections-overview.png)

- **s3** is only half a section. Its fit landed at 217° with shrinkage at the lower
  limit, the angle check flagged it, and it is **excluded**.
- **Fitted shrinkage** in the other four sections is 0.82–0.91 of the plan: the tissue
  shrank during processing.

### 2f. Which side is which [A1, A2]

The target pattern is left–right symmetric (target k mirrors k ± 3), so the image can't
tell which hemisphere holds targets 1–3. The code therefore reports **slots**: plan
positions under the assumption that targets 1–3 are in the image's lower hemisphere.

The empty spot is slot 3 in s2 and s4 but slot 6 in s5 and s6, so the sections were
mounted in different orientations. Every combination of mirrored and unmirrored
sections was scored on how well the sections agree about **targets 1, 2, 4 and 5 only**,
so the empty pair did not influence the choice.

- **Best combination [A1]:** s2 and s4 as scanned, s5 and s6 mirrored. Mean
  between-section SD 0.10, against 0.12 for the next best (s4 alone mirrored).
- **Independent check:** under that choice, the empty spot is the same target in all four
  sections.
- **Remaining ambiguity [A2]:** whether that spot is target 3 or target 6 depends on an
  overall left–right flip that the image can't settle. It is taken to be target 3,
  which the deck labels "No FUS control".

Coverage per target is then the mean of the four sections, with the min–max range
shown as bars **[A3]**.

### 2g. Which GFP channel [A7]

The scan has native GFP (FITC) and an anti-GFP antibody stain (TRITC). They disagree
sharply at target 6:

![Full-resolution crops from s4: target 1 (top) and target 6 (bottom), in native GFP, antibody stain and overlays](figures/histology-fitc-vs-tritc.png)

- **Target 1 (top row):** strong in both channels.
- **Target 6 (bottom row):** bright in FITC (99th percentile about 21,900 counts) but near
  background in TRITC (about 1,700). Each panel is contrast-stretched separately, so the
  TRITC panel looks brighter than it is.
- **FITC off-target signal:** FITC also marks a detached cerebellum fragment in s2 that
  TRITC does not, so FITC picks up some signal that isn't GFP.

The scatter therefore uses **TRITC**. Both channels are shown in the four-panel figure.

| Target | TRITC coverage (range) | FITC coverage (range) |
|---|---|---|
| 1 | 0.66 (0.46–0.75) | 0.29 (0.18–0.39) |
| 2 | 0.48 (0.40–0.55) | 0.24 (0.19–0.28) |
| 3 | 0.02 (0.01–0.03) | 0.00 |
| 4 | 0.48 (0.43–0.52) | 0.26 (0.16–0.41) |
| 5 | 0.25 (0.00–0.33) | 0.27 (0.20–0.31) |
| 6 | 0.18 (0.00–0.46) | 0.58 (0.11–0.76) |

At 0.75 mm (the placeholder radius, before 2026-09-30) the TRITC means were 0.82, 0.65,
0.02, 0.52, 0.31, 0.19. The wider disc takes in more of each plume's edge, so every
sonicated target drops. The TRITC ranking is unchanged, though targets 2 and 4 are now
level.

---

## Step 3 — joining dose to delivery

Mouse 1 was the one animal where the operator deviated from the plan. The lab confirmed
the sequence on 2026-09-18, and the acquisition timestamps stored in each recording
(`niscope.tracktime`) reproduce it exactly **[A4]**:

| Target | Recordings | Note |
|---|---|---|
| 1 | Target1 + Target2 + **Target3** | first three sonications all landed here — 420 bursts in total |
| 2 | Target2_Repeat | the 7th and last sonication |
| 3 | none | never sonicated — the no-FUS control |
| 4 | Target4 | |
| 5 | Target5 | |
| 6 | Target6 | |

- **Mouse 1 is the exception.** For every other animal, `TargetN` was fired at position N,
  and the spreadsheet's `Treatment #` is the firing order.
- **The spreadsheet's `Brain Region` column is correct**, including for Mouse 1. Its rows
  3–6 do, however, carry whole rows from the wrong runs, rotated by one (they hold
  Target6, Target3, Target4, Target5 where they should hold Target3, Target4, Target5,
  Target6), so the sheet understates what regions 4–6 received. Nothing here uses those
  values: doses come from the recordings.
- **Repeat sonications add up [A5]:** target 1's dose is the sum of its three
  recordings.
- **No FUS means zero dose [A6]:** the control target is plotted at 0.

| Target | A: measured dose | A: prescribed dose | B: measured dose | B: prescribed dose |
|---|---|---|---|---|
| 1 | 2.441 | 305.25 | 2.828 | 305.25 |
| 2 | 1.101 | 63.00 | 1.101 | 63.00 |
| 3 | 0 | 0 | 0 | 0 |
| 4 | 1.346 | 99.75 | 0.929 | 140.25 |
| 5 | 0.947 | 63.75 | 1.346 | 99.75 |
| 6 | 1.316 | 140.25 | 0.947 | 63.75 |

---

## Step 4 — the plots

[`scripts/mouse01_dose_vs_coverage.py`](../scripts/mouse01_dose_vs_coverage.py) writes the
joined table to `results/histology/mouse01_dose_vs_coverage.csv`. The Mouse 1 figures that
used to sit here (per-mouse panels and scatter) were retired on 2026-11-04 in favour of the
all-mice figures in `results/histology/slices/`; the table carries the same numbers.

### All combinations

- **Columns** are measured and prescribed dose.
- **Markers:** filled blue = TRITC (number = target), hollow orange = FITC for the same
  target, drawn 10 px to the right so the two don't overlap.
- **Bars** span the min–max across the four sections.
- **†** marks the recording where the safety cutoff fired.
- Each panel shows Spearman ρ for both channels.

Switching channels reorders the targets, which is why the choice of GFP channel matters
as much as the dose measure.

### The single correlation

The scatter at the top uses **measured dose and TRITC**:

- **Dots:** one per target, at the mean of the four sections, with the target number
  inside. The spread across sections is in the four-panel figure and the table in 2g.
- **Line:** ordinary least squares on the six target means.
- **Statistics:** `scipy.stats.pearsonr` and `spearmanr` on the six target means, so
  individual sections are not treated as independent points. The plot shows only r;
  the other values are in the table under [The result](#the-result).

Colors follow the project's dataviz palette. In the four-panel figure, TRITC and FITC
are also told apart by filled vs. hollow markers.

---

## Assumptions

| # | Assumption | Basis | If wrong |
|---|---|---|---|
| A1 | s2 and s4 as scanned; s5 and s6 mirrored | Best between-section agreement on targets 1, 2, 4, 5 (SD 0.10 vs 0.14). Consistent with the notch (bottom right on Mouse 1) and with target 3 being unsonicated | Coverage values get swapped between mirror pairs (1↔4, 2↔5, 3↔6) in some sections |
| A2 | The empty spot is target 3 | **Confirmed** by the lab: position 3 was never sonicated | — |
| A3 | Target coverage = mean of s2, s4, s5, s6 | The only four sections with a good fit | Depends on section depth, which is unknown |
| A4 | Recording → target as in step 3 | **Confirmed** by the lab and by the acquisition timestamps | — |
| A5 | Doses from repeat sonications at one target add | Simplest model | Target 1's dose would be overstated if only its last run mattered |
| A6 | The no-FUS control has zero dose | By definition | — |
| A7 | TRITC is the delivery measure | **Confirmed** by the lab: use the GFP stain, not native GFP | Target 6 would move from lowest delivery (after the control) to highest |
| A8 | All six targets lie at one depth (z = 0), so one horizontal section crosses all six at the same level | `posx.xyz` has z = 0 for every target | **Not true for Mouse 2**: The lab (2026-09-29) reports the head was rolled, right-side targets higher and left-side lower. Whether Mouse 1 was level is unknown. Where it isn't, one section samples the two sides at different depths, and the mean over sections (A3) mixes depths unevenly |
| A9 | Notch is on the animal's right for Mouse 1, left from Mouse 2 on | Lab, 2026-09-18; for Mouse 2 first reported right, then corrected to left on 2026-09-29, partly because left fitted the delivery and harmonic doses better | That reasoning uses the dose–delivery relationship this project is trying to measure, so the notch itself should be checked in the images before Mouse 2 is used as evidence |
| A10 | Every animal received the same AAV, AAV9-GFP at 7.6e12 vg/kg | Stated on the Mouse 2 summary (`docs/lab/Mouse_02_Summary.pdf`); assumed for the rest (Andrew, 2026-10-19). The lab's slides mention a 12/12 AAV9/AAV.CPP16 split with no per-mouse list | Within-animal comparisons are unaffected. Pooled comparisons across animals would mix capsids, and absolute GFP+ fractions would need per-capsid reading |
| A11 | Cumulative delivery is comparable across animals after dividing each animal's target totals by its mean target (`results/histology/slices/`) | Mouse 1 has 4 slices and Mouse 2 has 12; NeuN counts per ROI per slice differ ~3× between them (~1,600 vs ~5,100), so raw totals aren't comparable | It also removes real between-animal differences. Discussed with the lab 10/28; ΣGFP+ ÷ ΣNeuN needs no per-animal rescale |
| A12 | Sections are 30 µm thick and ~360 µm apart; Mouse 2 is two offset series of 6 with adjacent pairs | Lab, 2026-10-23, pending confirmation; the offset-series reading is our interpretation | Atlas area matching put Mouse 2's sections ~93 µm apart, and the removed `fus.reconstruct` used 250 µm (git tag `pre-simplification-2026-11-29`), so the 3D spacing and any volume (Σ area × spacing) would change |
| A13 | A target's brain region is its planned region in the lab's mask: T1/T4 anterior striatum, T2/T5 lateral striatum and cortex, T3/T6 thalamus, with T1–T3 on the animal's right (`scripts/region_delivery.py`) | `docs/lab/Mask_AAVTargets.nii` read through the Allen CCF at the planned depth | Sections sit ~1.7–2.7 mm deep, above most focal centres (2.9–3.7 mm), so the tissue inside a T3/T6 ROI may be hippocampus or cortex rather than thalamus; region effects would then describe target position, not tissue type |
| A14 | Mouse 6's sections are numbered in the order they appear inside each `.vsi` (series 2 = section 1 on the lab's imaging sheet) | Mouse 6 came as one `.vsi` per slide with 2-4 sections each; the lab's `IF_Images_Table.xlsx` lists sections per slide in order | The QC note for one section ("only one half of brain") would attach to the wrong scan; it does not change any measurement, only which section a QC comment describes |
| A15 | Delivery is linear in dose over the measured range | How every pooled r is computed (`scripts/slices_dose_delivery.py`) | Mouse 6's two highest-dose targets (2.02, 3.33) read below the line, and adding Mouse 6 moved the pooled ΣGFP+÷ΣNeuN r from +0.66 to +0.52. **Tested in `burst_ml/` (2026-11-16):** logit delivery linear in log dose, scored on held-out mice, covers the flattening, and a plateau (Emax) predicts no better. Pearson r on raw dose still assumes A15, so quote ρ or the log-dose fit. Mice 7–8 test it out of sample (`burst_ml/plan_external.md`, S2) |
| A16 | Mice 7–8 come from the same population as Mice 1–6: each gets a fresh animal effect drawn from the Mice 1–6 spread | How the external predictions are made (`burst_ml/bml/external.py`) | They were operated on a different day (2026-06-16; Mice 1–6 on 06-11), and their shared 120-burst / 0.75 treatment read higher (1.19, 1.38 vs 0.83–1.07). If a surgery day shifts the level, the intervals are too narrow for both mice at once (plan S4) |
| — | Circle radius 1.0 mm, threshold 5 SD, background σ 1 mm | Radius: half the ~2 mm lateral focal spot (lab, 9/18; precise dimensions to follow). Threshold and σ chosen before any coverage was computed | Threshold: target means shift by up to 4 percentage points at 4 or 6 SD. The FITC ranking is identical; in TRITC, targets 2 and 4 swap at 6 SD (they are level at 5). Radius: going from 0.75 to 1.0 mm lowered every sonicated target (T1 0.82 → 0.66) without reordering them. σ has not been tested at other values |

---

## What this does and doesn't show

**It shows the pipeline works end to end.** A `.vsi` scan and seven `.mat` recordings go
in, and one row per target comes out, with dose and delivery side by side. The
no-FUS control reads near zero in both GFP channels, which is the pipeline's most
basic sanity check.

**It does not show a dose–response relationship:**

- **Leverage:** r = 0.85 comes mostly from two high-leverage points. One is the control,
  which confirms FUS is needed at all. The other is target 1, whose dose is a sum of
  three runs under assumption A5. Across the four single-sonication targets, r = 0.12.
- **Sample size:** n = 6 targets from one animal, with no replication across animals.
- **Channel disagreement:** the two GFP channels disagree at one of six targets, and
  what that FITC-only signal is has not been established.

The p-value in the scatter should not be quoted as a result.

**What would firm it up:**

1. ~~Confirming which recordings went to which target position~~ — done (step 3).
2. Establishing what the FITC-only signal at target 6 is.
3. ~~Re-running with the 1.0 mm ROI radius implied by the focal spot~~ — done 2026-09-30.
4. More animals. Each imaged animal adds up to six targets, and within-animal
   comparisons (same skull, different exposures) are the strongest design here. Mouse 2
   arrived 2026-09-29.

---

## Reproduce

```bash
# acoustic side needs nothing beyond the .mat files
# tissue side: export sections (QuPath 0.7), then measure
PYTHONPATH=src python -m fus.histology export \
    data/histology/Mouse_01/Image.vsi data/processed/histology/Mouse_01/ds4
PYTHONPATH=src python -m fus.histology measure \
    data/processed/histology/Mouse_01/ds4/section_s*.ome.tif \
    --csv results/histology/mouse01_slots.csv

# join (assumptions live at the top of this script)
PYTHONPATH=src python scripts/mouse01_dose_vs_coverage.py

# README example: target 1 vs the no-FUS control on section s4
PYTHONPATH=src python scripts/mouse01_example_figure.py
```

Outputs go to `results/histology/`. The method figures in this document live in
`docs/figures/`.
