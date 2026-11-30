# Pre-registered (2026-11-29): external test on Mice 7 and 8

Committed with the predictions, **before the Mice 7–8 scans were downloaded**, so before any of
their sections was oriented, finetuned or measured. The plan is not edited after the score is
run. Deviations go in a *Deviations* section at the end, with the reason.

## Why

Every number in `README.md` comes from leave-one-animal-out on the same six mice the models
were designed on. Mice 7 and 8 (AAV9, like 1–6) are the first animals no part of this
analysis has seen. They are also the first from the second surgery day (2026-06-16; Mice 1–6
were all 2026-06-11).

## What is frozen

- **The fits.** Every model of `README.md` (M1–M5b), fitted by `bml.run` on all 35 sonicated
  targets of Mice 1–6 with the **11/17 zones** (re-measured 2026-11-29). The 1,000 draws per
  model that prediction uses are saved in `results/external_m7_m8/frozen/`, with their SHA-256
  and the hash of the training labels in `provenance.json`. `bml.external score` refuses to run
  if the draws change. Later changes to the Mice 1–6 labels (for example the missing Mouse 3–5
  scans arriving) do not touch the frozen fits; the score notes them.
- **The predictions.** `results/external_m7_m8/predictions.csv`: for each model and target, the
  median and 5/25/75/95% of the predicted GFP+ fraction in a new animal (a fresh animal effect
  per mouse, 200 per draw). Doses are the recordings' cumulative 2nd harmonic; TargetN =
  position N for both mice. The neuron count is set to 15,085, the median per-target ΣNeuN of
  Mice 1–6; the score recomputes with the measured counts.
- **The code.** `bml/external.py` (`predict` now, `score` once). Tests in
  `tests/test_external.py`.

## How Mice 7–8 are measured

Fixed now, so the measurement can't drift towards the predictions:

1. **Outcome:** ΣGFP+ ÷ ΣNeuN over every kept section, pipeline B (`fus.cells`): NeuN = CY5,
   anti-GFP = TRITC, GFP+ above 4.05× the slice's median anti-GFP over tissue. If the new
   scans' channels are named differently, map them by stain, not by which looks better.
   Pipeline A (pixel coverage) is reported beside it, not scored.
2. **Zones:** template from the orientation clicks, then finetuned **by anatomy**, as for
   Mice 1–6, at the template size (no resizing). Sensitivity, reported with the score:
   pipeline A with `fus.histology measure --template-only` (plain template circles, which
   can't be pulled onto the GFP).
3. **Exclusions** are decided at the click step, before anything is measured, with a reason in
   the `notes` column of `data/section_orientation.csv`: torn, one hemisphere only, unstained,
   or no tissue at the targets, plus anything the lab's QC sheet marks not usable. No section is
   dropped after its numbers are seen. If one has to be, the score is reported both ways.
4. **Review ✓** on every kept section before scoring.

## Questions and how each is read

Primary model: **M3a** (logit delivery linear in log dose, one offset per animal).

**Primary**

- **P1. Does dose predict delivery in a new mouse?** Joint elpd of M3a minus M1 (animal only, no
  dose), per held-out mouse. *Supported* if positive in both mice. For scale, the six LOAO
  folds gave +7.15 in total (`results/comparison.csv`).
- **P2. Are the predictive intervals honest?** Share of the 12 targets inside M3a's 50% and 90%
  intervals, and mean PIT. Read as *calibrated* if at least 9 of 12 are inside the 90%
  intervals. The six targets of a mouse share one animal effect, so a mouse at the edge of the
  population moves all six together; say so if that is what happens.
- **P3. Does dose order the targets within a mouse?** Spearman ρ between dose and the observed
  fraction, per mouse. *Supported* if positive in both. (LOAO mean +0.74, `results/calibration.csv`.) Under M3a the
  predicted order is the dose order: Mouse 7 T3 > T4 > T1 > T5 > T2 > T6; Mouse 8 T2 > T4 >
  T6 > T5 > T3 > T1.

**Secondary**

- **S1. Burst record.** Δelpd of M4, M5a and M5b against M3a, per mouse. The README's null is
  *replicated* unless a burst model is positive in both mice. Two mice can't overturn six
  folds: a model positive in both is a reason to refit at eight mice under the README's rule,
  not a result on its own.
- **S2. Saturation.** The same for M3b against M3a, plus the PIT under M3a of the two highest
  doses, Mouse 7 T3 (3.23) and Mouse 8 T2 (2.82). Both above 0.9 would mean M3a over-flattens;
  both below 0.1, that delivery saturates harder than a log-dose slope allows.
- **S3. Region.** Within each mouse, `logit(f_hi) − logit(f_lo) − β1·(log d_hi − log d_lo)`
  with β1 the frozen M3a posterior median, so the mouse offset cancels. Predicted from Mice
  1–6 (`results/histology/region/`): **T1 below T4** and **T6 below T3**, in each mouse. With
  two mice this updates the 5/5 count; it gives no p-value of its own. In Mouse 8, T1's dose
  (0.45) is a third of T4's (1.38), so the raw order is expected anyway: only the adjusted
  contrast counts.
- **S4. Mouse level and surgery day.** Each mouse's level (logit GFP+ at dose 1): the mean of
  `logit(f) − b·log d` over its targets, with `b` the shared slope of `scripts/mouse_effect.py`
  fitted to Mice 1–6. The slope and Mice 1–6's levels are frozen in `provenance.json` (range
  7–37% GFP+, as in `results/histology/mouse_effect/mouse_level.csv`). No claim from two mice.
  Both outside the range on the same side would be a hint of a day effect, to raise with the
  lab, not a finding.

## What happens after

`bml.external score` runs once, when both mice are measured and reviewed. It writes
`verdicts.csv`, one row per question above with its value and its reading under these rules,
beside the full tables. Its CSVs are committed as they come out and the results are written
below. Pooling all eight mice and re-running the
LOAO analysis is a separate, later step: those numbers are not the external test.

## Predictions (M3a; generated, from `results/external_m7_m8/predictions.csv`)

| Mouse | Target | Dose | Predicted GFP+ (median) | 50% interval | 90% interval | Predicted rank |
|---|---|---|---|---|---|---|
| 7 | T1 | 1.19 | 25% | 13–41% | 2.6–67% | 3 |
| 7 | T2 | 0.73 | 15% | 6–29% | 0.6–54% | 5 |
| 7 | T3 | 3.23 | 53% | 35–70% | 13.3–89% | 1 |
| 7 | T4 | 1.34 | 28% | 15–45% | 3.4–70% | 2 |
| 7 | T5 | 0.98 | 21% | 10–36% | 1.6–62% | 4 |
| 7 | T6 | 0.49 | 10% | 3–21% | 0.1–45% | 6 |
| 8 | T1 | 0.45 | 8% | 2–19% | 0.1–43% | 6 |
| 8 | T2 | 2.82 | 49% | 32–66% | 11.5–87% | 1 |
| 8 | T3 | 0.49 | 10% | 3–21% | 0.1–45% | 5 |
| 8 | T4 | 1.38 | 29% | 16–45% | 3.5–71% | 2 |
| 8 | T5 | 0.55 | 11% | 4–23% | 0.2–48% | 4 |
| 8 | T6 | 1.25 | 27% | 14–43% | 2.9–68% | 3 |

The intervals are wide because a new mouse's level is unknown: Mice 1–6 span 7–37% GFP+ at dose 1, and the six targets of a mouse move together. Within a mouse, M3a predicts only the order (by dose) and the spacing (slope 1.10 logit per log dose, from `results/posterior_summary.csv`). Other models' predictions are in the CSV.

## Results (scored 2026-11-29 17:37)

Written after the score; nothing above this heading has been edited. `bml.external score` ran on
the committed code against the frozen draws, and its six CSVs share one timestamp (17:37:42),
consistent with a single run. Full tables are in `results/external_m7_m8/` (`verdicts`,
`comparison`, `calibration`, `contrasts`, `scores`, `scored_targets`).

| Question | Value | Reading |
|---|---|---|
| P1 dose predicts in a new mouse | M3a - M1: +1.24 (M7), +3.38 (M8) | supported |
| P2 intervals honest | 7/12 in 50%, 12/12 in 90%, mean PIT 0.49 | calibrated |
| P3 dose orders targets | M7 rho +0.49, M8 rho +0.83 | supported |
| S1 burst record adds nothing | m4 -1.13/-0.55; m5a -0.61/-0.41; m5b -0.86/-0.46 | replicated |
| S2 saturation | M3b - M3a -0.20/-0.31; PIT M7 T3 0.60, M8 T2 0.66 | neither |
| S3 M7 T1 vs T4 (anterior striatum, right vs left) | +1.87 | as predicted |
| S3 M7 T6 vs T3 (thalamus, left vs right) | -0.61 | not as predicted |
| S3 M8 T1 vs T4 (anterior striatum, right vs left) | +0.64 | as predicted |
| S3 M8 T6 vs T3 (thalamus, left vs right) | +0.57 | as predicted |
| S4 mouse level vs Mice 1-6 | M7 -1.39 (inside; range -2.56 to -0.55), M8 -1.53 (inside; range -2.56 to -0.55) | no hint |

M3a against what was measured (ΣGFP+ ÷ ΣNeuN, pipeline B; generated from `scored_targets.csv`):

| Mouse | Target | Dose | Predicted (median) | 90% interval | Observed | Inside 50% | Inside 90% |
|---|---|---|---|---|---|---|---|
| 7 | T1 | 1.19 | 25% | 2.6–67% | 10.1% | no | yes |
| 7 | T2 | 0.73 | 15% | 0.6–54% | 15.9% | yes | yes |
| 7 | T3 | 3.23 | 53% | 13.3–89% | 59.4% | yes | yes |
| 7 | T4 | 1.34 | 28% | 3.4–70% | 45.4% | no | yes |
| 7 | T5 | 0.98 | 21% | 1.6–62% | 6.2% | no | yes |
| 7 | T6 | 0.49 | 10% | 0.1–45% | 25.2% | no | yes |
| 8 | T1 | 0.45 | 8% | 0.1–43% | 8.6% | yes | yes |
| 8 | T2 | 2.82 | 49% | 11.5–87% | 59.6% | yes | yes |
| 8 | T3 | 0.49 | 10% | 0.1–45% | 13.2% | yes | yes |
| 8 | T4 | 1.38 | 29% | 3.5–71% | 38.1% | yes | yes |
| 8 | T5 | 0.55 | 11% | 0.2–48% | 1.5% | no | yes |
| 8 | T6 | 1.25 | 27% | 2.9–68% | 19.5% | yes | yes |

- **The two highest doses.** Mouse 7 T3 (3.23) and Mouse 8 T2 (2.82) read 59.4% and 59.6%, a
  little above M3a's medians (53%, 49%) and well inside its intervals. Mouse 6 T6 (3.33) read
  17%, so the flattening seen in Mouse 6 was not reproduced at these two doses.
- **The largest misses** are in Mouse 7 (T4 +17 points, T6 +16, T1 -15, T5 -15 against the
  median); every one is inside its 90% interval.
- **Pipeline A, beside B (not scored).** Across the six target means, rho with dose is +0.26
  (Mouse 7) and +0.83 (Mouse 8) on pixels, +0.49 and +0.83 on cells
  (`results/histology/slices/README.md`).
- **Region.** With these two mice T1 < T4 at matched dose holds in 7/7 mice on cells (p 0.024)
  and T3 > T6 in 6/7 (p 0.167) (`results/histology/region/README.md`). The caveat on Mouse 8
  T4 is under Sensitivity.

Checks made after the score (2026-11-29, evening):

- Everything above the Results heading, `bml/external.py`, `predictions.csv`,
  `provenance.json` and the seven frozen draw files are unchanged since the pre-registration
  commit (15d495f). The draw files match their
  SHA-256 in `provenance.json`, and the SHA-256 of the Mice 1-6 label rows still equals
  `labels_mice_1_6_sha256`, so the fits' training data is unchanged. Two Mouse 5 scans arrived
  with the 11/29 download; both were excluded at the click step (Deviation 1), so they add no rows.
- Both mice's export metadata name the channels DAPI, CY5, TRITC, FITC, the same names as Mice
  3-6 (plus DAPI). NeuN = CY5 and anti-GFP = TRITC therefore applied unchanged; nothing was
  remapped.
- The committed pipeline-A CSVs reproduce exactly (every numeric column) when
  `fus.histology measure --orientation` is re-run on the current clicks and finetuned zones.
  This was checked because `data/roi_locations.csv` was last saved after Mouse 7 was first
  measured. Pipeline B's CSVs hold the same nine kept sections (5 and 4).

## Sensitivity: pipeline A on template circles (plan item 2; run after the score)

`scripts/external_template_sensitivity.py`. The statistic was fixed before its first run: a
target's pixel delivery is its mean TRITC coverage over the kept sections, compared between the
finetuned zones that were scored and plain template circles. Outputs: `template_only_summary.csv`,
`template_only_targets.csv`; the circles are in `results/histology/mouse0N_template_only_slots.csv`.

| Mouse | Sections | rho, finetuned | rho, template circles | Rank agreement | Median / 90th pct / max change in a ROI's coverage |
|---|---|---|---|---|---|
| 7 | 5 | +0.26 | +0.26 | 1.00 | 0.00 / 0.003 / 0.08 |
| 8 | 4 | +0.83 | +0.77 | 0.94 | 0.00 / 0.06 / 0.34 |

Mouse 7 does not depend on the placement. In Mouse 8 the difference is one target, T4 (mean
coverage 0.40 with the finetuned zones, 0.27 with circles), whose order against T6 swaps. Most of
it is one ROI: the finetuned T4 circle in `img07_s0` sits 625 px (0.93 of the ROI radius, 669 px)
from its template position and reads 0.402 there against 0.058 at the template position, about
two-thirds of the gap; `img01_s0` (+0.09) and `img09_s0` (+0.07) add most of the rest. No other
ROI in Mice 7-8 moves by more than 0.10.

**Post hoc** (added after the first run, once the table showed this; descriptive, not a
registered question): the S3 contrast repeated on pixel coverage,
`logit(hi) - logit(lo) - beta * (log d_hi - log d_lo)`, at beta = 1.2 (`results/histology/region/`'s
pixel slope; 1.0 and 1.5 are in `template_only_contrasts.csv`):

| Pair | Finetuned zones | Template circles |
|---|---|---|
| Mouse 7, T1 vs T4 | +0.61 | +0.52 |
| Mouse 7, T6 vs T3 | -1.20 | -1.20 |
| Mouse 8, T1 vs T4 | +0.29 | **-0.31** |
| Mouse 8, T6 vs T3 | +0.48 | +0.53 |

Three of the four keep their sign under both placements and at all three slopes. Mouse 8's T1 vs
T4 does not: on pixels it is positive with the finetuned T4 zones at beta 1.0 and 1.2, and
negative with template circles at every slope (it is also negative with finetuned zones at beta
1.5). The scored cell-based S3 for that pair (+0.64) therefore rests on the finetuned T4 zones. It
cannot be re-checked on cells here, because `fus.cells` has no option to run on template circles.

## Deviations

1. **Exclusion reasons were not written.** *Plan:* "Exclusions are decided at the click step,
   before anything is measured, with a reason in the `notes` column of
   `data/section_orientation.csv`." *What happened:* 13 of the 22 Mice 7-8 sections are marked
   `exclude = yes`, and none has a note. Mouse 7 keeps 5 of 10 (excluded: `w4sl1_01_s2`,
   `w4sl1_01_s4`, `w4sl2_01_s2`, `w4sl2_01_s3`, `w4sl2_01_s4`). Mouse 8 keeps 4 of 12 (excluded:
   `img02_s0`, `img04_s0`, `img05_s0`, `img06_s0`, `img08_s0`, `w3sl1_01_s2`, `w3sl1_01_s3`,
   `w3sl1_01_s4`). The lab's QC sheet has no rows for Mice 7-8, so it cannot supply them. The two
   recovered Mouse 5 scans (`w10sl1_01_s0`, `w10sl2_01_s0`) are excluded without a note either.
   *What the files show about timing:* no excluded section has orientation clicks, and neither
   pipeline's CSVs hold a measurement for one, so no section was dropped after its numbers were
   seen. That is inferred from the outputs; nothing records when each decision was made.
   *Reason:* **not recorded; to be added by the investigator** (torn, one hemisphere only,
   unstained, no tissue at the targets, lab QC not usable, or another, stated).
   *Effect:* the primary outcome uses only the 9 kept sections. The plan's "score both ways"
   cannot be done, because an excluded section has no clicks to place zones from.
2. **Review ✓ was not done before scoring.** *Plan:* "Review ✓ on every kept section before
   scoring." *What happened:* none of the 9 kept sections has a `review` verdict in
   `data/section_orientation.csv` as committed. *Reason:* **not recorded.** *Effect:* unknown
   until the review is done. The T4 zone of `img07_s0` (Sensitivity) is the placement most worth
   a look. *Review done (date, outcome):* **pending.**
3. **The template-only sensitivity was not run with the score.** *Plan:* "reported with the
   score". *What happened:* it was run afterwards (above). *Reason:* **not recorded.** The
   pixel-scale S3 contrast was added after the first run and is post hoc.
4. **Pipeline B was not re-run on template circles.** The plan asked for pipeline A only, and
   `fus.cells` uses the saved zone when there is one and writes straight to
   `results/histology/cells/`. The consequence is stated under Sensitivity.
