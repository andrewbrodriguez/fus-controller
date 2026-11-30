# Where the project is — updated 2026-11-29

Week ~11 of 13. This file is the moment-in-time picture; the durable method write-ups are in
`docs/`.

---

## One-paragraph summary

Both halves of the pipeline work, and **all eight imaged brains are measured**. The acoustic side
reproduces the lab's own numbers on all 138 targets of mice 2–24. The tissue side turns a
whole-slide scan into delivery per target, two ways in the same hand-placed ROIs: **pixel
coverage (pipeline A)** and the **fraction of NeuN cells tagged GFP+ (pipeline B**, StarDist,
GFP+ above 4.05× that slice's background). The two agree at r = 0.97 over 258 ROIs. Mice 1–8:
**43 sections, 48 targets** (47 sonicated). Within every animal, higher-dose targets carry more
delivery (ΣGFP+÷ΣNeuN vs dose r = +0.62 to +0.95 in all eight). Pooled across animals r is
**+0.62** (ρ +0.69): it fell to +0.53 at six mice because Mouse 6's two highest doses did not
deliver proportionally more, and recovered because Mice 7–8's highest doses (3.23, 2.82) read
59–60%. No single mouse drives the pooled result; the one influential point is still Mouse 6 T6,
and only under a straight-line fit. **The pre-registered external test on Mice 7–8 was scored
once (11/29, 17:37)**: dose predicts delivery in new mice (P1 supported), the intervals are
calibrated (12/12 inside 90%), dose orders targets (P3 supported), and the burst-record null
replicated (`burst_ml/plan_external.md`). It was scored before the plan's own conditions were met
(no exclusion reasons and no review ✓ on Mice 7–8; the plan lists them as Deviations). A post hoc
`final_model/` (BubbleBeat, BubbleGPS) found a within-mouse sideband-sync signal worth testing on
new mice; it is exploratory and its "external" numbers are not an external test. The remaining
gaps are validation, not throughput: no hand count has scored pipeline B, Mice 1–2 and 7–8 have
no review ✓ on record, the cross-animal measure is still unsettled, and the 11/18 meeting isn't
written up.

**Deliverable plan: analysis finishes 2026-11-30 on Mice 1–8; from 2026-12-01 the work is the
journal-style write-up, with the Mice 7–8 external test as its validation section.**

## Since 11/29 (evening)

- **Mice 7–8 downloaded, ingested and measured.** The lab's whole IF folder came down as one zip
  (93.9 GB, CRC-checked, zip deleted) and replaced the raw copies of Mice 1–6; every existing `ds4`
  export still resolves to its scan. `histology.slide_prefix` now parses the Mice 7–8 names
  (`w10sl1_01`, `w4sl1_01`, `img01`, …; checked on every real file). Both mice export DAPI, CY5,
  TRITC and FITC, so NeuN = CY5 and anti-GFP = TRITC applied unchanged.
  - **Mouse 7: 5 kept of 10 sections** (`w10sl1_01_s2`–`s4`, `w4sl1_01_s3`, `w4sl2_01_s5`).
    **Mouse 8: 4 kept of 12** (`img01`, `img03`, `img07`, `img09`). 43 kept sections in all, with
    pipelines A and B on every one.
  - **No exclusion has a written reason and no kept section has a review ✓.** The plan required both
    before scoring (`plan_external.md`, Deviations 1–2). The 13 excluded sections have no clicks and no
    measurements, so none was dropped after its numbers were seen (inferred from the outputs, not
    recorded). **Open 0 is yours:** the reasons and the review.
  - Mouse 5's two recovered first scans (`5.10.1_01`, `5.10.2_01`) arrived and are excluded, also
    with no reason. Mice 3–4's missing scans did not arrive (3 and 4 short by the lab's sheet).
  - Re-run at eight mice: `slices_dose_delivery.py`, `reference_target.py`, `region_delivery.py`,
    `dose_delivery_by_region.py`, `leave_one_out.py`, `mouse_effect.py`. **Not** re-run:
    `top_k_sections.py` (no quality ranks for Mice 7–8; its outputs are the six-mouse ones) and the
    exploratory `bml.encoder` and `bml.learners`. `bml.run` stays at Mice 1–6 by design.
- **Pre-registered external test scored (17:37), once.** The plan, scorer, predictions and the seven
  frozen draw files are untouched since the pre-registration commit, and the Mice 1–6 label digest
  still matches. Results are in `burst_ml/plan_external.md` (below the plan) and
  `burst_ml/results/external_m7_m8/`:
  - **P1 supported** (elpd over no-dose +1.24 in M7, +3.38 in M8). **P2 calibrated** (12/12 inside
    90%, 7/12 inside 50%, mean PIT 0.49). **P3 supported** (ρ +0.49, +0.83).
  - **S1: the burst-record null replicated** (M4, M5a, M5b negative in both mice).
  - **S2: neither.** M7 T3 (3.23) and M8 T2 (2.82) read 59.4% and 59.6%, a little above M3a's medians
    and well inside its intervals. Mouse 6's flattening (17% at 3.33) was not reproduced.
  - **S3:** T1 < T4 as predicted in both mice (+1.87, +0.64); T6 < T3 as predicted in Mouse 8
    (+0.57), reversed in Mouse 7 (−0.61). **S4:** levels 20% (M7) and 18% (M8) at dose 1, inside
    Mice 1–6's 7–37%: no hint of a surgery-day effect.
  - **Template-only sensitivity (pipeline A, run afterwards).** Mouse 7 is identical (ρ +0.26 both
    ways). Mouse 8's ρ goes +0.83 → +0.77, from one target: the finetuned T4 zone in `img07_s0` sits
    625 px (0.93 of the ROI radius) from its template position and reads 0.402 there against 0.058.
    On pixels the sign of Mouse 8's T1-vs-T4 contrast depends on it (post hoc), so the scored S3 for
    that pair rests on a hand placement. `fus.cells` can't run on template circles, so B was not
    re-checked. `scripts/external_template_sensitivity.py`.
- **Eight-mouse results** are in "Results at eight mice" below: pooled r +0.53 → **+0.62**, ρ +0.66
  → +0.69. Leave-one-out: dropping any one mouse moves pixel r by at most 0.06; on cells only
  Mouse 6 stands out (r +0.62 → +0.73 without it, p 0.046 against random six-target drops); Mouse 6
  T6 is still the largest single-target mover (+0.10 on cells, +0.06 on pixels) and, without it, ρ
  only goes +0.69 → +0.71. Mouse effect: shared slope 1.50 (90%: 1.06–1.93), so doubling the dose
  ≈ 2.8× the odds; repeated-measures r +0.69 (df 38); levels at dose 1 from 7% (M3) to 36% (M2);
  level vs the shared treatment's voltage r −0.03 and vs its dose r +0.20 (n = 8, exploratory).
- **`final_model/` (BubbleBeat, BubbleGPS): post hoc, not pre-registered.** Built after the Mice 7–8
  labels existed (final feature code saved 17:56, labels 17:36). Two within-mouse "sideband sync"
  features (`dz7`, `dz8`: burst-to-burst correlation and coupling of the controller's harmonic and
  wideband readings), an animal-level post-ramp plateau feature (`u3`), and for BubbleGPS a
  target-site prior. Its README reports LOAO R² 0.369 (dose only) → 0.498 (BubbleBeat) → 0.545
  (BubbleGPS) over 8 mice, and an "external" check on Mice 7–8. A review on 11/29 (agent; scratch
  scripts, not committed):
  - **What holds up.** dz7/dz8 correlate +0.41 with the dose-adjusted residual (N = 47). They are the
    top two of the 8 screened features in Mice 1–6 alone (+0.42, +0.40), come out +0.40 and +0.49 in
    Mice 7–8 alone (n = 12), are positive in 8/8 mice, survive a min-p correction for the 8-feature
    screen (p ≈ 0.01; 0.06 on Mice 1–6 alone), and are not a burst-count proxy (partial r +0.39).
  - **What doesn't.** The "external" numbers refit only coefficients on Mice 1–6; the features and the
    models (best of at least ten candidates) were chosen with all eight mice visible. Elpd gains over
    the dose-only baseline are +3.9 ± 2.8 (1.4 SE) and +6.0 ± 3.1 (1.9 SE); `burst_ml`'s own bar was
    above 2 SE. "7/8 mice" is by RMSE (by elpd BubbleGPS wins 6/8). 54% of BubbleBeat's gain is the
    animal-level `u3` term (8 animals, r +0.63, p 0.09, best of three candidates). BubbleBeat does not
    improve within-mouse ranking (ρ 0.72 → 0.69; external 0.66 → 0.60). BubbleGPS's ranking gain comes
    with a position prior (T1 < T4, confounded with firing order) and cannot be used at new
    coordinates. The 90% intervals cover 85% (BubbleBeat) and 83% (BubbleGPS), against 89% for dose
    only and 94% for M3a. Both centre their features on the mouse's whole session, so neither can run
    online as specified. dz7 and dz8 are one signal (r = 0.82).
  - **Treat it as a candidate.** A real test needs new mice with predictions frozen before any tissue
    arrives, as for 7–8. Mice 9–12 (AAV9, the same 06-16 session) have recordings in the zip; ask the
    lab whether they will be imaged.
- **Tests:** `tests/` 54 pass, `final_model/` 27, `burst_ml/` 63. `burst_ml` was 57 of 58:
  `test_35_sonicated_targets` failed because `bml.data.load_design()` had no mouse filter and
  returned eight mice. It and `load_labels()` now default to Mice 1–6 (`PREREGISTERED_MICE`);
  `mice=None` gives all, and both are tested.
- **Disk: 12 GB free (98%), 16 GB (97%) after a cleanup.** Raw histology 88 GB, the acoustic zip
  45 GB, exports 22 GB (19 GB now). The raw scans and the zip are the only copies. At Andrew's OK,
  12 exports of Mice 1–6 sections excluded before any measurement were deleted (3.0 GB): Mouse 3
  `w10sl1_03_s0`, `w11sl2_03_s0`; Mouse 4 `w10sl2_02_s0`; Mouse 5 `w10sl1_01_s0`, `w10sl1_03_s0`,
  `w10sl2_01_s0`, `w11sl2_01_s3`; Mouse 6 `w10sl1_01_s2`, `w10sl1_01_s5`, `w10sl2_01_s2`,
  `w10sl2_01_s3`, `w11sl1_01_s3`. Re-create one with `fus.histology export` from its raw `.vsi`
  (QuPath) if it is ever needed. Kept on purpose: Mouse 1 `section_s3` (it is in the Mouse 1
  reference CSV), Mouse 3 `w10sl1_02_s0` (measured, then excluded 11/17), and the 13 Mice 7–8
  exports (their exclusion reasons still need a look; 4.8 GB can go once they are written).
- **Not yet looked at by a person:** every regenerated figure (`slices/`, `region/`, `mouse_effect/`,
  the four `burst_ml/results/*.png`, the five `final_model/results/figures/`) and the Mice 7–8 ROI
  placements (that is the review).

## Since 11/29 (morning)

- **Lab email (11/29):** Mice 7 and 8 are in Dropbox, with decks ordered superior to inferior
  (sections are horizontal, so that is the cutting axis: the section order for these two). He
  also added missing data for Mouse 5 "or maybe 04". Mouse 3's missing first scans aren't
  mentioned. Transcribed in `docs/lab/correspondence.md` (local). Downloaded that
  afternoon as one zip (see Since 11/29 (evening)).
- **What Mice 7–8 bring** (from the recordings, `results/acoustic_eda/recordings.csv`):
  - first animals from the **second surgery day** (2026-06-16); all of Mice 1–6 were 06-11;
  - **high doses:** Mouse 7 T3 3.23 and Mouse 8 T2 2.82, near Mouse 6 T6 (3.33, the one
    influential point), so they test the flattening directly;
  - the shared 120-burst / 0.75 treatment is Mouse 7 T1 (1.19) and Mouse 8 T4 (1.38), above
    every one of Mice 1–6 (0.83–1.07);
  - Mouse 7 T5 hit the 0.125 V cap.
- **Re-measured with the 11/17 zones (Open 0 done).** `fus.histology measure --orientation`
  now uses each section's finetuned shapes from `data/roi_locations.csv`, as the notebook's
  Measure cell does (`--template-only` for plain circles). Pipeline A and B re-run on all 34
  kept sections, then every downstream script and `burst_ml` (`bml.run --force`). Pixel
  coverage moved by a median of 0 and at most 0.10 per ROI. What moved downstream:
  - pooled ΣGFP+÷ΣNeuN r +0.52 → **+0.53**, ρ +0.65 → +0.66; GFP+ area r +0.56 → +0.57, ρ
    +0.66 → +0.68;
  - within-mouse r (cells) M1 +0.72, M2 +0.83, M3 +0.85, M4 +0.69, M5 +0.79, M6 +0.62;
  - leave-one-out: dropping any mouse moves pixel r by at most 0.06; without Mouse 6, cells r
    +0.71 (p 0.048 against random 6-target drops). Without Mouse 6 T6 alone: A 0.57 → 0.66,
    B 0.53 → 0.68; ρ A 0.68 → 0.70, B 0.66 → 0.69; log-dose r (B) 0.58 → 0.66;
  - region: T1 < T4 in 5/5 mice, cells p **0.047**, pixels 0.067; T3 > T6 p 0.072; thalamus
    at matched dose +0.02 (p 0.95);
  - mouse effect: shared slope 1.52 (doubling dose ≈ 2.9× the odds), repeated-measures r +0.68
    (cells); levels at dose 1 from 7% (M3) to 37% (M2);
  - top-k: pixels +0.67 (k = 1) to +0.57 (all), cells +0.55 to +0.53;
  - `burst_ml`: verdict unchanged. vs M3a: M4 +0.41 (SE 1.39), M5a −0.23 (0.83), M5b −0.53
    (0.94); M3b +0.03 (0.64). Dose over no dose +7.15 (SE 1.83, 3.9 SE); held-out Spearman
    +0.74; 50/90% intervals cover 51%/94%. ρ = 1.33 (0.85–2.09), γ = −0.83 (−1.78 to +0.01).
    Dose for 20% GFP+ in a new mouse **0.82 (90%: 0.25–2.61)**, about 10-fold.
  - The exploratory encoder and learners were **not** re-run (labels as of 11/18).
- **Mice 7–8 predictions frozen and committed** before download (`burst_ml/plan_external.md`,
  `burst_ml/bml/external.py`, `burst_ml/results/external_m7_m8/`). The Mice 1–6 fits' draws
  are saved with hashes; `bml.external score` refuses to run if they change. The plan fixes the
  measurement (pipeline B, finetuned by anatomy, exclusions decided at the click step with a
  written reason) and how each question is read: P1 dose beats no-dose in both mice, P2 at
  least 9/12 inside the 90% intervals, P3 dose orders targets in both, plus burst models,
  saturation, T1/T4 and T3/T6, and the surgery-day level. M3a's predicted medians run from 8%
  (Mouse 8 T1) to 53% (Mouse 7 T3), with wide intervals because a new mouse's level is unknown.
- **Not yet looked at by a person:** every regenerated figure in `results/histology/slices/`,
  `region/`, `mouse_effect/`, and the four `burst_ml/results/*.png`.

## Since 11/18 (morning)

- **One encoder over every burst spectrum doesn't beat dose** (`burst_ml/bml/encoder.py` →
  `burst_ml/results/exploratory_encoder/`; Andrew's idea; exploratory, design fixed before any
  delivery fit, run once). Autoencoder and PCA, 3-number latent, fitted label-free to all
  18,031 bursts of 24 mice. Scored on held-out mice like burst_ml: latent + dose vs dose alone
  −1.90 (SE 0.76, autoencoder) and −2.41 (1.08, PCA); latent alone −4.39 and −5.00. The latent
  recovers log dose (R² 0.89–0.92), so it saw the 2nd harmonic; nothing else in it predicts
  delivery. Same verdict as the burst models. Labels are the 11/17 evening ones (old zones).
- **Standard learners don't either** (`burst_ml/bml/learners.py` →
  `burst_ml/results/exploratory_learners/`; all 22 runs reported). Eight learners (incl. an MLP,
  forest, boosting, GP) × three feature sets (dose; 23 engineered; mean spectrum). No learner
  given more than the dose beats the dose line (held-out RMSE 1.32 on logit), and all 14 do
  worse than on the dose alone. The MLP is worse than predicting the training mean. On dose alone,
  boosting bends the curve and beats the line (1.10, 6/6 mice): a hint about saturation, not a
  result (the pre-registered Emax didn't win).

## Since 11/17 (evening)

- **Mouse 3 `w10sl1_02_s0` excluded** as a bad slice (Andrew's call; `exclude = yes` with a
  note in `data/section_orientation.csv`). It was low-signal and mostly added NeuN cells. Mouse
  3 now has 4 kept sections, 34 in all. Re-ran `slices_dose_delivery.py`, `reference_target.py`,
  `region_delivery.py` and `dose_delivery_by_region.py`. What moved:
  - pooled ΣGFP+÷ΣNeuN r +0.52 (unchanged), ρ +0.63 → +0.65; GFP+ area r +0.56, ρ +0.67 → +0.66;
  - Mouse 3 within-mouse r +0.85 → +0.86 (cells), +0.82 → +0.84 (pixels);
  - T1 < T4 still 5/5 mice, but cells p 0.047 → **0.052**, pixels 0.083 → 0.071. T3 > T6 p 0.067
    → 0.074. Thalamus at matched dose +0.07 (p 0.85).
  - **`burst_ml/` was not re-run.** It reads `cumulative_dose_delivery.csv`, so its committed
    results are for the 35-section data. Expect small shifts.
- **Finetuning moved out of the ingest notebook** into `scripts/finetune_rois.py`: every kept
  section of every mouse in one napari window (`--mouse N` for one). It prints what moved.
- **Zones re-finetuned (11/17) but not yet measured.** Zones moved in 25 of 34 kept sections, by
  up to 0.5 mm, most in Mice 1 and 2; sizes are unchanged. Mouse 5's `w11sl2_01_s2` was
  finetuned for the first time. **Every number in this file still uses the old zones** (Open 0).
- **Sections ranked for quality, all six mice** (`scripts/rank_sections.py` →
  `data/section_quality.csv`, rank 1 = best, no notes yet). The window shows each section
  straightened with its zones, so it needs orientation clicks: Mouse 6's five excluded sections
  have none and couldn't be ranked. **The ranking wasn't blind**: the thumbnails show the GFP.
- **Top-k sections** (`scripts/top_k_sections.py` → `results/histology/slices/top_k_sections.*`):
  dose vs delivery using only each mouse's k best-ranked sections. Pooled r over 36 targets:

  | k | Sections | A (pixels) | B (ΣGFP+÷ΣNeuN) |
  |---|---|---|---|
  | 1 | 6 | +0.68 | +0.55 |
  | 2 | 12 | +0.67 | +0.55 |
  | 3 | 18 | +0.62 | +0.46 |
  | 6 | 27 | +0.55 | +0.46 |
  | 12 (all) | 34 | +0.56 | +0.52 |

  - Fewer, better sections read a little higher on pixels, but the 90% interval on r is about
    ±0.15–0.2, so it's within noise.
  - Mice disagree. Mouse 2 improves with more sections (B +0.57 → +0.82). Mouse 6 gets worse
    (A +0.84 → +0.60). Mouse 4's pixel r drops from +0.91 to +0.45 when its 3rd and 4th
    sections go in.
  - Before using top-k as a rule: the ranking saw the GFP (circular), and k would be picked
    after seeing this trace.
- **Leave-one-out** (`scripts/leave_one_out.py` → `results/histology/slices/leave_one_out.*`).
  - **No mouse is a clear outlier.** Pixels: dropping any one mouse moves r by at most 0.05
    (0.53–0.61 vs 0.56), inside what dropping 6 random targets does (−0.07 to +0.10).
  - Cells: only Mouse 6 stands out, r 0.52 → 0.69 without it (5% of random 6-target drops move
    r that far). Its slope is about 0.2× the others' and it reads 21 points below their fit,
    but it still ranks its own targets (r 0.63).
  - Mice differ in level on cells (M1 +17, M2 +13, M3 −9, M6 −21 points against the others'
    fit). That's the mouse effect, not an outlier.
  - **One dose dominates: Mouse 6 T6** (3.33, the highest in the study; 17% GFP+). Cook's
    distance 1.2 (A) and 2.0 (B), against a flag of 0.11. Dropping it alone: A 0.56 → 0.64, B
    0.52 → 0.67. No other target moves r by more than 0.07.
  - **It's a straight-line effect.** ρ barely moves without it (A 0.66 → 0.67, B 0.65 → 0.67),
    and on log dose B goes 0.57 → 0.65. That is A15 again, which the pre-registered log-dose
    model already handles. Quote ρ or the log-dose fit rather than linear r.
- **Missing scans traced (lab sheet `docs/lab/IF_Images_Table.xlsx` vs the files).** The sheet
  lists 9 more imaged sections for Mice 3–5 than we have (10/9/7 vs 7/5/5), and all 9 are the
  first scan (`_01`) on their slide; the slide overviews arrived without them. Mapping rule
  (inferred, not confirmed): sheet "section n" = scan `_0n`, or the nth section inside a
  multi-section file. Mouse 3's `3.10.2_01` image data is present but misfiled inside
  `_Image_Cntr_3.11.2_03_/` with no `.vsi` (header read: 16-bit, ~34,800 × 29,200 px);
  `3.11.2_01` has a `.vsi` but no data. Re-downloads of Mice 3 and 4 were byte-identical to what
  we had (zips deleted after checksum checks). Up to 8 usable sections if the lab re-uploads.
  Ask on 11/18.
- **The sheet's "ignore" verdicts are all applied.** It marks 4 sections "Not ok / Not great /
  Not very good": 3 are excluded here, the 4th (Mouse 4 `4.11.2_01`) never arrived. We also
  exclude 8 the sheet doesn't flag (our calls): Mouse 3 `w10sl1_02_s0`, `w10sl1_03_s0`; Mouse 5
  `w11sl2_01_s3`; Mouse 6's five. Mouse 4's two "Pretty good – thalamus lost" sections are kept;
  they are its two lowest-ranked, the ones that drop its pixel r in the top-k trace.
- **Within-mouse trends and the mouse effect** (`scripts/mouse_effect.py` →
  `results/histology/mouse_effect/`; cells, logit vs log dose, 35 sonicated targets).
  - Positive in all six mice. Repeated-measures r +0.67 on cells (p 6e-5) and +0.60 on pixels.
    Separate slopes fit no better than one shared slope (p 0.40): doubling the dose multiplies
    the odds of a neuron being GFP+ by 2.8 (90%: 1.9–4.0).
  - Mice differ a lot in level: at dose 1, M1/M2 36%, M5 22%, M4 17%, M6 10%, M3 7% GFP+.
    That's an odds ratio of 7 between highest and lowest, about 4× in dose. Mouse level is 34%
    of the variance on cells.
  - **Exploratory, six mice:** level doesn't track the drive voltage on the shared treatment (r
    −0.08) and only loosely its dose (r +0.54, p 0.27).
- **Not yet looked at by a person:** `top_k_sections.png`, `leave_one_out.png`,
  `mouse_effect/within_mouse_trend.png`, `mouse_effect/mouse_level_vs_acoustics.png`, and the
  regenerated slices and region figures.

## Since 11/16

- **Burst-level models (`burst_ml/`, merged 11/17).** Question: does modelling each burst
  predict delivery better than the cumulative 2nd harmonic, for a mouse the model hasn't seen?
  35 sonicated targets in Mice 1–6, delivery ΣGFP+÷ΣNeuN. Seven beta-binomial models (numpyro),
  each scored by fitting on five mice and predicting the sixth. The models, priors and the
  rule for winning were committed (d90a650) before any model saw delivery data. Full write-up
  in `burst_ml/README.md`; generated tables in `burst_ml/results/README.md`.
  - **Verdict: no.** Against the AUC model (logit delivery linear in log dose, one offset per
    mouse), Δelpd is M4 timing +0.27 (SE 1.25), M5a per-burst power −0.27 (0.59), M5b power
    + bands −0.54 (0.91). The bar was Δ > 0 and Δ/SE > 2. M4's small gain comes from holding
    out Mouse 1 alone.
  - **The lab's third suggestion** (same dose as few intense bursts vs many weak): per-burst
    power ρ = 1.28 (90%: 0.80–2.04). ρ = 1 means only the total counts, and it is well inside
    the interval. Report it as "no detectable difference at n = 35", not "no difference".
    "Intensity" here is each burst's emitted 2nd harmonic, not drive pressure.
  - **Timing:** γ = −0.78 (−1.74 to +0.09), leaning toward early bursts counting more; 0 is
    inside the interval. **Broadband, sub- and ultraharmonic weights are ≈ 0.**
  - **Dose itself predicts delivery in an unseen mouse:** +7.11 over no dose (SE 1.38, 5.1
    SE). The held-out predicted order within a mouse matches the observed order (mean Spearman
    +0.71). The 50% and 90% held-out intervals cover 49% and 94% of targets.
  - **A15 resolved:** a log-dose curve covers Mouse 6's flattening. A plateau (Emax) predicts no
    better (−0.25, SE 0.42).
  - **Dose for 20% GFP+ neurons in a new mouse: 0.86 (90%: 0.22–3.24).** That's a 15-fold
    range, mostly mouse-to-mouse (SD 0.61 on the logit scale). The mouse, not the burst record,
    is now the limit for a delivery-setpoint controller. An animal-level covariate (drive
    voltage needed, reference-target dose) is the next question, but six mice give it six data
    points.
  - **Robustness (not in the plan):** without Mouse 1 T1 (three sonications), every verdict
    holds.
  - **Four figures in `burst_ml/results/` have not been looked at by a person.**
- **Review ✓ recorded for every kept section of Mice 5 and 6** (11/17).

## Since 11/13

- **Mouse 5 re-downloaded and Mouse 6 ingested (11/16).** The old 3.2 GB `Mouse_05/` was
  deleted and replaced with the lab's full re-upload (5.4 GB, 23 files, CRCs verified), which
  adds **well 11 slide 2** (`Image_Cntr 5.11.2_01.vsi`, two sections in one file). The updated
  Mouse 3/4/5 decks (ordered roughly dorsal to ventral) replaced the 11/01 ones in
  `data/histology/`. Andrew clicked and finetuned the new sections; both pipelines were re-run.
  - **Mouse 5 now has 3 kept sections** (was 2): `w10sl1_02_s0`, `w10sl2_02_s0`,
    `w11sl2_01_s2`. `w11sl2_01_s3` is excluded.
  - **Mouse 6 has 7 kept sections of 12**: `w10sl1_01_s3`, `_s4`, `w11sl1_01_s2`, `_s4`,
    `_s5`, `w11sl2_01_s2`, `_s3`. Five are excluded, but the lab's QC sheet flags only one
    ("only one half of brain"). **Andrew's reasons for the other four aren't written down** —
    worth noting before the meeting.
  - **Well 10 is still short.** The sheet lists 5 imaged sections for Mouse 5 well 10; we have
    3 scans. The re-upload didn't add them. Ask on 11/18.
- **Bug fixed: template-placed sections were silently dropped.** `measure` leaves the `target`
  column blank when it uses plain template circles instead of finetuned shapes, and
  `scripts/slices_dose_delivery.py` dropped those sections. Mouse 5's new `w11sl2_01_s2` was
  the first to hit it. The script now maps slot → target from the notch click, like the ingest
  notebook. **Any new reader of `mouseNN_template_slots.csv` must do the same**
  (`docs/histology-pipeline.md`, Known problems 0).
- **All analyses re-run on six mice** (`MICE` in `slices_dose_delivery.py` is now the single
  place the mouse list lives; `region_delivery.py` and `reference_target.py` follow it).
- **New figure**: `scripts/dose_delivery_by_region.py` →
  `results/histology/region/dose_delivery_by_region.png`. Every target on one axis, dose
  against %GFP+ neurons, coloured by region. Human-checked 11/16. It shows the regions mixed
  throughout: thalamus sits further right (more dose), not higher at matched dose.

### Results at eight mice (43 sections; 11/17 zones, re-measured 11/29; Mice 7–8 added 11/29)

| Pooled over 48 targets | r | ρ |
|---|---|---|
| ΣGFP+ ÷ ΣNeuN | **+0.62** (+0.53 at six mice, +0.66 at five) | +0.69 |
| GFP+ area ÷ animal mean | +0.66 | +0.69 |
| GFP+ cells ÷ animal mean | +0.61 | +0.68 |

Per animal, ΣGFP+÷ΣNeuN vs dose: M1 +0.72, M2 +0.83, M3 +0.85, M4 +0.69, M5 +0.79, M6 +0.62,
M7 +0.77, M8 +0.95. Within-slice ρ is positive in 28/28 clear slices (A, median +0.60) and 27/28
(B, +0.71).

**Why pooling got weaker at six mice, and recovered at eight:** without Mouse 6 the pooled cells r
is +0.73 (+0.71 at six mice), and most of that was its T6 alone. Mouse 6 ranks its own targets fine,
but its two big doses (T3 2.02, T6 3.33) read 24.6% and 17.1%, below a straight line. That is
**assumption A15**: delivery fitted as linear in dose looked as if it saturates. The log-dose fit
handles it (pre-registered `burst_ml`; a plateau adds nothing), and Mice 7–8 settle it for now: their
two highest doses (3.23, 2.82) read 59–60%, on the log-dose line (S2: neither flattening nor a
steeper rise). Mouse 6 looks like the exception; its slope is about 0.2× the others'. Quote ρ or the
log-dose fit rather than linear r.

**Mouse 6 as an out-of-sample test** of what the lab suggested on 11/09. Predictions were
written in chat before measuring but **were never committed**, so this is weaker than a real
pre-registration — say so if it goes in the write-up.
- ✓ dose ranks delivery within sections (3/3 clear slices, 5/7 overall)
- ✓ T5 lowest (dose 0.43 → 1.2% GFP+)
- ✗ T6 highest: T3 is (dose 2.02 → 24.6%) with T6 second (17.1%)
- ✓ T1 < T4 on cells (9.7% vs 16.3% after the 11/29 re-measure) despite T1 getting *more* dose (1.04 vs 0.92); a tie on pixels

**Region, at eight mice** (`results/histology/region/README.md`):
- **No region effect at matched dose.** Cells: thalamus +0.21 (p 0.50), anterior striatum +0.00
  (0.99), lateral striatum / cortex −0.21 (0.50). Pixels: thalamus +0.30 (0.29), anterior
  striatum −0.18 (0.54), lateral −0.12 (0.67).
- **T1 < T4 holds in 7/7 mice**: cells p **0.024**, pixels p 0.077 (0.047 and 0.067 at six). It was
  the pre-registered S3 prediction and came out as predicted in both new mice. Mouse 8's gap is
  small (−0.19 at the shared cell slope) and, on pixels, depends on one hand-finetuned zone (Since
  11/29 (evening)).
- **T3 (right thalamus) > T6 (left) in 6/7 mice**, p 0.167 (Mouse 7 reversed, −1.36). **New: T2 > T5
  in 6/8 mice**, cells p 0.049, pixels 0.029; one of six uncorrected pair and region tests per
  measure, so don't lean on it.
- Still confounded: T1 is always fired first, so side and firing order can't be separated.

## Since 11/11

- **Lab update 11/09** (correspondence kept locally in `docs/lab/correspondence.md`). **Meeting
  Wed 11/18, 11:15.** All imaging done except Mouse 5 well 11 slide 1. AAV: mice 1–12 AAV9,
  13–24 AAV.CPP16, so **every imaged mouse is AAV9** and capsid is not a factor. Three analyses
  suggested: by region (done), T1 vs T4 (done), and same dose from different parameters (done
  11/17 in `burst_ml/`; see Since 11/16).
- **New lab files, in `docs/lab/`**: `AAV_By_TreatmentLocation.pptx` (bursts, MPa, dose per
  target, Mice 1–6; Mouse 6's doses match our recordings) and `IF_Images_Table.xlsx`
  (per-section imaging QC, Mice 2–6). **The sheet lists more sections than we have scans** for
  Mice 3/4/5 (10/9/7 vs 7/5/3). Mapping its rows to our scan names is not done.

## Since 11/04

- **Region analysis, first pass (11/13)** (`scripts/region_delivery.py`). Superseded by the
  six-mouse run above; method unchanged: logit(delivery) against log dose with one offset per
  mouse, residuals compared by region and by left/right pair, 20,000 within-mouse permutations.

## Since 11/01

- **Repo simplified (11/04): aggregate figures only.** Removed ~60 per-mouse, per-section and
  per-session images and `scripts/aligned_sections.py`. The numbers stay in the CSVs; old
  images are in git history.

## Since 10/28 (updated 2026-11-01)

- **Mice 3, 4, 5 imaged and measured.** Format from Mouse 3 on: one scan per `.vsi`, named
  `Image_Cntr_<mouse>.<well>.<slide>_<scan>` (export prefix `w<well>sl<slide>_<scan>`), with
  **three channels, CY5/TRITC/FITC, no DAPI**. Mouse 3's `_Image_Cntr_3.11.2_03_/` also holds a
  stray `_Image_Cntr 3.10.2_01_` stack and a `.vsi` that won't open.
- **Coverage varies a lot between sections, most likely because of cut depth.** Some sections
  show only T2, in Mouse 4 and Mouse 2 alike, suggesting the lateral plumes reach higher into
  cortex. A hypothesis, not tested.

## Since 10/20

- **Lab update 10/23**: sections 30 µm thick, ~360 µm apart (to confirm with Josh); Mouse 2 is
  probably two offset series of 6. Preferred outcome measures: GFP+ cells summed over sections,
  then area above a per-mouse threshold, then background-normalised mean intensity. Ceiling
  hits are across the four surgery days, not time within a session.

## Since 9/30

- **Meeting 10/2.** Delivery is summed over all slices of an animal, not normalised per slice.
- **Acoustic features vs delivery** (`src/fus/features.py`,
  `scripts/acoustic_features_vs_delivery.py`). 15 pre-registered features vs 2f AUC alone, on
  11 labelled targets. **No multi-feature model beats AUC convincingly** (best gain had
  permutation p 0.23 and failed leave-one-mouse-out). Treat the screen as hypotheses. The
  15-feature screen itself hasn't been re-run at six mice, but `burst_ml/` (Since 11/16) has
  now tested bands, timing and per-burst power at 35 targets: none beat the AUC.

## What exists and is trusted

| Piece | State |
|---|---|
| `src/fus/extract.py` | Python port of `nt_ExtractHarmonicData.m`. All 138 targets of mice 2–24 match the lab's sheet to 4 dp (`docs/acoustic-extraction.md`) |
| `src/fus/histology.py` | `.vsi` → per-target GFP coverage. ROI r = 1.0 template mm (1.74 mm diameter on tissue). `export --prefix/--series`; `measure --orientation` uses finetuned shapes where saved (since 11/29), `--template-only` for circles |
| `src/fus/orientation.py` | napari: `annotate` (centre, front, notch side) and `review` (✓/✗). Each window writes only its own fields |
| `src/fus/rois.py` + `data/roi_locations.csv` | Hand-finetuned T1–T6 shapes per section. **All kept sections of Mice 1–8 finetuned** (Mice 1–6 re-finetuned 11/17, measured 11/29) |
| `data/section_orientation.csv` | 70 rows for Mice 1–8, clicks on all 43 kept sections. Review ✓ on every kept section of Mice 3–6; **none on record for Mice 1–2 or 7–8**, and no exclusion reason for Mice 7–8 (Open 0, 1) |
| `src/fus/cells.py` | **Pipeline B**: per-ROI cell count and GFP+ fraction. Run on every kept section of Mice 1–8; ~1–1.5 min per section on `segmentation_alpha/.venv-stardist-gpu` |
| `src/fus/archive.py` | Reads recordings straight out of `data/acoustic/US_Data.zip` (48.6 GB, all 24 mice). **The only copy — don't unpack it** |
| `src/fus/reconstruct.py` | Loose 3D stack of one animal: clicks for alignment, atlas spacing, Gaussian depth blending |
| `notebooks/ingest_new_histology.ipynb` | Per-animal workflow: export → orient → measure → review |
| `scripts/finetune_rois.py` | napari: move and resize T1–T6 on every kept section of every mouse in one window (`--mouse N` for one); writes `data/roi_locations.csv` |
| `scripts/rank_sections.py` + `data/section_quality.csv` | Qt window: rank one mouse's sections by quality from straightened thumbnails with zones. All six mice ranked 11/17. Only `top_k_sections.py` reads it |
| `scripts/top_k_sections.py`, `scripts/leave_one_out.py` | Sensitivity of the pooled result: each mouse's top-k ranked sections; drop each mouse, then each target |
| `scripts/mouse_effect.py` | Within-mouse trends, each mouse's level (shared-slope fit), and levels vs the shared treatment's acoustics → `results/histology/mouse_effect/` |
| `burst_ml/bml/encoder.py` | Exploratory: autoencoder and PCA over every burst spectrum (label-free, 24 mice), then delivery from the latent, scored like burst_ml → `burst_ml/results/exploratory_encoder/` |
| `burst_ml/bml/learners.py` | Exploratory: eight standard learners × three feature sets, sonication record → delivery, per held-out mouse → `burst_ml/results/exploratory_learners/` |
| `tests/` | 54 tests, passing (`final_model/` 27, `burst_ml/` 63) |
| `burst_ml/` | Pre-registered burst-level models. Own environment `burst_ml/.venv` (jax, numpyro). Per-burst cache in `burst_ml/cache/` (git-ignored; rebuild with `.venv/bin/python -m bml.cache` from `burst_ml/`, reads the zip). Full run `.venv/bin/python -m bml.run` (~20 min; re-run 11/29); 63 tests; `bml.data` defaults to Mice 1–6 (`PREREGISTERED_MICE`) although the labels file holds 8. `bml/external.py` + `plan_external.md`: frozen Mice 1–6 fits and committed predictions for Mice 7–8, scored once on 11/29 (results and deviations in the plan) |
| `final_model/` | **Exploratory, post hoc** (11/29): BubbleBeat/BubbleGPS vs 2nd-harmonic AUC, LOAO on Mice 1–8; 27 tests. Not pre-registered (Since 11/29 (evening)) |
| `scripts/external_template_sensitivity.py` | Pipeline A on plain template circles for Mice 7–8, the plan's sensitivity run after the score → `results/histology/mouse0[78]_template_only_slots.csv`, `burst_ml/results/external_m7_m8/template_only_*.csv` |

## Open — blocking or slowing

0. **Mice 7–8: exclusion reasons and review ✓** (`plan_external.md`, Deviations 1–2). Yours to do.
   - **Reasons** (the `notes` column of `data/section_orientation.csv`). Mouse 7: `w4sl1_01_s2`,
     `w4sl1_01_s4`, `w4sl2_01_s2`, `w4sl2_01_s3`, `w4sl2_01_s4`. Mouse 8: `img02_s0`, `img04_s0`,
     `img05_s0`, `img06_s0`, `img08_s0`, `w3sl1_01_s2`, `w3sl1_01_s3`, `w3sl1_01_s4`. Mouse 5 (recovered
     scans): `w10sl1_01_s0`, `w10sl2_01_s0`. The plan's vocabulary: torn, one hemisphere only,
     unstained, no tissue at the targets, lab QC not usable. Then fill in Deviation 1's reason.
   - **Review ✓** on the 9 kept sections: `notebooks/ingest_new_histology.ipynb`, the review cell,
     with `MOUSE = 7`, then `8`. Look at `img07_s0`'s T4 zone first. Then record the date and outcome
     in Deviation 2 and re-run `scripts/slices_dose_delivery.py` if anything is marked wrong.
   - **Recovered scans:** Mice 3 and 4 are still 3 and 4 sections short by the lab's sheet. Ask.
   - Not needed for the analysis: the section order for Mice 7–8 (the decks are images; a person
     maps slide to scan).
   - A pooled eight-mouse `burst_ml` re-run (not the external test): `bml.run` has no mouse option
     yet; `load_design(mice=None)` gives the data. Add one that requires `--out`, as `--exclude` does.
1. **Review verdicts.** Every kept section of Mice 3–6 is reviewed ✓. Mice 1–2 (4 and 12 kept sections)
   and Mice 7–8 (5 and 4) have no verdict on record. The analysis only drops sections marked *wrong*,
   so they are included either way.
2. **Hand count for pipeline B.** A blinded neuron and GFP+ count in a plume core, a plume edge
   and background. This is decision 001's pre-registered test and the biggest hole a reviewer
   would find. **Nothing else validates the delivery measure.**
3. **Cross-animal normalisation is still unsettled.** ΣGFP+÷ΣNeuN is the candidate (needs no
   rescale), but it has not been chosen formally. Decide it before the write-up, not during.
   Leave-one-out adds a second choice: linear r swings on one point (Mouse 6 T6); ρ and the
   log-dose fit don't.
4. **Why Mouse 6's five sections were excluded** isn't recorded anywhere. They have no clicks,
   so the ranking window can't show them, and `section_quality.csv` has no notes yet.
5. **Section order, spacing and starting depth** are still assumed (filename order, 250 µm).
   Asked 10/20 and 11/01; ask Josh directly.
6. **FITC-only signal at Mouse 1 T6.** Unexplained.
7. **The 11/18 meeting isn't written up.** `notes/meeting_11-18.md` "Notes from the meeting" is
   empty; `notes/notes-for-next-time.txt` has four lines (variability of the shared treatment's
   acoustics across mice; latent space, done 11/18; Paxinos atlas; smaller templates with Z).
   What was decided on the cross-animal measure, the section rule and the hand count isn't
   recorded.

## Findings that exist only here

Computed but **not yet scripted or written into `docs/`**. Re-derive before citing:

- Every mouse has the same reference target, 120 bursts at goal 0.75. Across animals the
  cumulative 2nd harmonic ranges 0.70–1.73 (21% CV) and mean voltage 0.067–0.116 V (14% CV).
- After removing the N × goal trend, ~21% of the remaining variance is animal-level and ~79%
  target-level. That argues for within-animal contrasts.
- `Mean MPa` = 4.05 × `Mean Voltage` and `Mean MI` = MPa / √0.837 — fixed conversions, not
  independent predictors.
- Stored burst count = programmed + 15 for mice 1–6 and + 12 for mice 7–24.
- **Ceiling hits by position** (mice 2–24): P1–P6 had 0, 6, 1, 0, 5, 3 of 23. Lateral P2/P5
  account for 11/46 against 4/92 elsewhere (Fisher p 0.001). Per session: 1, 1, 3, 6.
- **Candidate adjacent Mouse 2 pairs** (NeuN-count profile, r ≥ 0.98): slide01_s2↔slide04_s2,
  slide01_s3↔slide04_s3, slide02_s3↔slide02_s4. Weak; don't set the order from it.
- **The design does contrast few-intense vs many-weak bursts** (11/17, from the `burst_ml`
  cache; 35 targets):
  - bursts per target 55–450, median 100 (450 is Mouse 1 T1's three sonications);
  - mean 2nd harmonic per burst 42–289, median 76;
  - 37 pairs of targets within 15% of each other's dose but at least 1.5× apart in burst count.

  So the ρ null isn't from a lack of variation.

## Traps for whoever picks this up

- **`burst_ml/bml/data.py` is pinned to Mice 1–6** (`PREREGISTERED_MICE`), though the labels file holds
  eight. `load_labels(mice=None)` and `load_design(mice=None)` give all. `bml.external` reads the CSV
  itself and is unaffected.
- **`final_model/` is post hoc.** Its Mice 7–8 "external" numbers refit only coefficients; don't quote
  them as an external test (Since 11/29 (evening)).
- **`fus.cells` has no template-only or output-path option** and writes straight to
  `results/histology/cells/`, so re-running it on Mice 7–8 overwrites the scored cell counts.
- **`mouseNN_template_slots.csv` holds finetuned shapes where saved** (its `placement` column says
  which), whatever the name. The plain-circle sensitivity for Mice 7–8 is
  `mouse0[78]_template_only_slots.csv`.
- **`fus.histology measure` reads finetuned shapes only with `--orientation`** (fixed 11/29;
  before that it silently measured template circles). Without `--orientation` it fits the plan
  to the GFP, which is the Mouse 1 reference only (`mouse01_slots.csv`).
- **Don't re-run `bml.external predict`.** It refuses once `predictions.csv` exists; the frozen
  draws in `burst_ml/results/external_m7_m8/frozen/` are the pre-registration, and are the one
  exception to `burst_ml/results/**/*.npz` being git-ignored.
- **Template-placed sections leave `target` blank** in `mouseNN_template_slots.csv`. Map slot →
  target from the notch click. This silently cost a slice once (fixed 11/16).
- **The spreadsheet's Mouse 1 rows 3–6 are rotated by one run.** Read doses from the recordings.
- **Slot ≠ target.** Mirroring comes from the notch clicks (`orientation.is_mirrored`), or
  `KNOWN_MIRRORED` for Mouse 1.
- **`mouse01_slots.csv` is the GFP-fit reference** every Mouse 1 number in `docs/` comes from.
  Click-based runs write `mouseNN_template_slots.csv`; don't overwrite the reference.
- **Don't run `histology.tissue_mask` on a crop.** On an all-tissue crop Otsu splits bright from
  dim tissue instead of tissue from glass.
- **The segmentation models have their own environments** in `segmentation_alpha/`:
  `.venv-stardist-gpu` (what `fus.cells` uses), `.venv-stardist` (CPU), `.venv` (Cellpose).
- **Pipeline B scores are fold over the slice's background**, not the pilot's 0.0575 percentile
  scale.
- **Disk is tight (~16 GB free, 97% full, after the 11/29 cleanup).** Exports are ~0.4 GB per section
  (19 GB for all eight mice); full-resolution exports are ~7 GB each; a new mouse is 8–17 GB raw. Delete
  full-resolution exports when done.
- **Use `.venv/bin/python`**: system `python3` is 3.9.
- **Agents here are text-only**: any regenerated figure needs a human to look at it.

## Next steps, in the order I would do them

**Now:**
- **Mice 7–8: exclusion reasons and review ✓** (Open 0), then fill in `plan_external.md`
  Deviations 1–2. The external result can't be cited cleanly until they are done.
- Look at the regenerated figures before showing or citing them (Since 11/29 (evening), last bullet).
- Write up the 11/18 meeting (open 7) while it can still be remembered.

**Analysis to finish by 11/30 (now Mice 1–8):**
1. ~~Re-measure with the 11/17 zones~~ (done 11/29). ~~Ingest Mice 7–8 and score the external test~~
   (done 11/29, with the deviations above).
2. **Hand count** (open 2) — the only validation of pipeline B.
3. Decide the cross-animal measure, and whether the headline is ρ / the log-dose fit rather than
   linear r. At eight mice r and ρ are close (+0.62, +0.69) and Mouse 6 T6 no longer decides the
   answer. Write the choice into the scripts as the default.
4. Decide the section rule: every kept section, or top-k by a quality ranking done blind to the GFP
   with k fixed first. (`top_k_sections.py` is six-mouse; Mice 7–8 have no ranks.)
5. Freeze the dataset with a git tag and re-run every script from scratch, `burst_ml` included.
6. Optional: re-run the 15-feature screen at 47 targets. `burst_ml` already covers bands, timing and
   per-burst power, so expect nothing new.

**Ask the lab:** whether Mice 9–12 (AAV9, the same 06-16 session; recordings are in the zip) will be
imaged, and for Mouse 3's and Mouse 4's missing scans. If 9–12 are coming, freeze `final_model`
predictions for them first, before any tissue arrives.

**From 12/01: write-up.** Draft journal manuscript by end of reading period. On current data that is:
- a validated pipeline (once the hand count is done);
- a consistent within-animal dose–delivery relationship in eight animals;
- a calibrated leave-one-mouse-out baseline (log dose with a per-mouse offset);
- a pre-registered null for burst-level features, replicated on two new mice;
- a pre-registered external test on two new mice from another surgery day (scored 11/29, with the
  deviations stated);
- `final_model` as an exploratory candidate, labelled as such.

It is not a controller that hits a delivery target in a new mouse. Say that in the design
section rather than presenting it as a shortfall.
