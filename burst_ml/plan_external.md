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
