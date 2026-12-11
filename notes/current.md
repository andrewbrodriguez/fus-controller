# Where the project is — handoff state, 2026-12-11 (the NewScopeTool section is as of 12/11; everything else is as of 2026-11-29)

The project is complete and handed off as of 2026-12-11. This file is the moment-in-time picture; the durable method
write-ups are in `docs/`. New here? Read the root `README.md` ("Start here") first, ideally with a coding agent.

## Handoff (2026-12-11)

The project is finished. No new stage, experiment or model is planned. What exists: the acoustic extraction (all 24 mice), the
tissue measurement and dose–delivery analysis (Mice 1–8, two pipelines), the pre-registered burst models and their external
test (Mice 7–8), the exploratory BubbleBeat/BubbleGPS models, the NewScopeTool readout with a retrainable model file, and the
manuscript draft (`docs/manuscript/`). What follows lists what is done, what is not verified, and what was left open for
whoever continues. Nothing in it is waiting on a reply or in progress.

- **Decision 12/11: the NewScopeTool readout has no lab-PC stage.** Stage 3 (the controller's simulate mode on the lab's
  Windows PC) is dropped from the spec (v7) because the lab cannot be reached for it. The readout stays as built: checked on
  this Mac, including the lab's own controller run with emulated devices (Stage 2b). It has never run on the lab PC, with
  the real drivers or a real FFT, or on an animal, and the lab has not reviewed the hook or the decider. The dose stop is
  off by default; don't arm it on an animal. If the lab takes it up: `matlab/` (`README.md`), `matlab/hook.patch`, the spec.
- **Decision 12/11: the readout is made to be taken on standalone, with the model as a file the lab can retrain.**
  Three layers: the lab's code (at most the one hook line), our `.m` files (no model number in any), and one frozen
  `matlab/delivery_models.json` (schema 2). `scripts/fit_delivery_model.py` refits BubbleBeat from a CSV with one row per
  target (`data/delivery_training_targets.csv`, the 47 rows; `matlab/export_training_rows.m` writes a saved session's rows;
  the lab adds `k` and `n` from its histology), checks the result with the same rules MATLAB's loader applies and prints the
  leave-one-mouse-out record. A refit from the committed rows reproduces the shipped BubbleBeat table exactly; the file may
  omit M3a and M2. Lab-facing description: `docs/newscopetool-integration/model-file.md` (spec v8). Never run on the lab PC or
  on the lab's labels; the feature definition is fixed (a new feature is new MATLAB code); M3a and M2 are not retrainable here.
  **Considered, not done:** have the decider drive the window too, so that the lab edits nothing in `ScopeToolController.m`
  (the hook stays as an option), and split `matlab/` into a shipped folder and a dev folder (the lab would add one `addpath`
  line). The install today is 12 files copied in plus the hook line and four Controller Script lines
  (`docs/newscopetool-integration/README.md`, top).
- **Left open, for whoever continues** (each is an item under "Open items" below): Mice 7–8 exclusion reasons and review ✓
  (Open 0); the cross-animal measure and the section rule (Open 3, Analysis 3–4); the pipeline B hand count (Open 2), which
  nothing yet validates pipeline B against; a person looking at the regenerated figures and the readout's windows (agents here
  can't); freezing the dataset with a git tag and re-running every script (Analysis 5); the tier-3 simplification call.
- **Known stale numbers outside this file:** the manuscript's NewScopeTool paragraph (`docs/manuscript/manuscript.tex`, ~line
  340) quotes 195 tests, 48 MATLAB checks and "<1.3 ms max overhead"; today there are 274 tests, 51 MATLAB checks, and the
  committed timings show up to 1.8 ms (pop-up) and 2.9 ms (decider). Parity (4.2e-16) is unchanged. The manuscript was not edited.
- **Try the readout:** `docs/newscopetool-integration/README.md` has the install steps, four demos (a headless replay, the MATLAB
  window, the lab's controller before and after on emulated devices, a different model file) and the retrain steps.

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
new mice; it is exploratory and its "external" numbers are not an external test, though a nested
check of the feature choice supports the sync features. The remaining
gaps are validation, not throughput: no hand count has scored pipeline B, Mice 1–2 and 7–8 have
no review ✓ on record, the cross-animal measure is still unsettled, and the 11/18 meeting isn't
written up.

**Deliverable plan: analysis finishes 2026-11-30 on Mice 1–8; from 2026-12-01 the work is the
journal-style write-up, with the Mice 7–8 external test as its validation section.**

## Since 12/09: the NewScopeTool readout (updated 12/11)

The running 2nd-harmonic dose of the target being sonicated, and a model's "if stopped now" GFP+ band, inside the
lab's `NewScopeTool` controller. Spec `docs/newscopetool-integration/` (v7), MATLAB `matlab/` (`README.md`), Python side
`src/fus/online.py`, `replay.py`, `readout.py`. The lab asked for it to live in the controller's decider function and
described `NewScopeTool` as beta software; the controller lets a function of one's own be named through
`parameters.CONTROLLERNAME`, so `matlab/ScopeTool_Decider_Dose.m` runs the lab's decider, returns its voltage unchanged and
adds the dose and prediction (the pop-up and its one-line hook stay as the display). The lab's messages are in
`docs/lab/correspondence.md` (local only).

**Decision 12/10: BubbleBeat is the default model** (the project's call; spec §3–§4, v6). Not the fitted BubbleBeat: it
centres its sync terms on the whole session and takes the mouse's level from all six targets, which no live readout knows.
`final_model/live.py` refits it causally (level from the targets so far; sync against the mouse's targets so far, on after 45
bursts) on Mice 1–8. Leave-one-mouse-out: log-odds RMSE 1.119 vs 1.176 for dose alone (fitted, non-causal: 1.049), Δelpd
+1.18 (SE 1.65), 4/8 mice better; GFP+ RMSE 16.4 vs 17.5 points (`final_model/results/live_bubblebeat_scores.csv`). **Within
noise, post hoc, no held-out test**: badged `EXPLORATORY - POST HOC`. Its sync term rises with wideband events (the interlock
confound below), so it is shown on its own line as information, and neither term reaches the voltage or the dose stop. Its
inputs are the lab decider's `NMCavH2`/`NMCavWB` and goals, assumed to be the older controller's `HH`/`WB` ×20 (spec A23,
unchecked on a NewScopeTool session). At the end of each target the live features equal the training ones (Mice 1–8,
`tests/test_bubble.py`); MATLAB equals Python at every burst. M3a and M2 stay on the drop-down, tables unchanged.

**Done, on this Mac (MATLAB R2026b):**
- Stage 0: the online dose reproduces `cum_2nd_harmonic_xlsx` on all 145 recordings (1.6e-15), `results/online_dose/`. New on
  12/10: the training spectra equal the formula of the PicoScope code NewScopeTool runs (`training_fft_check.csv`, 4 recordings,
  at most 8e-14), so the *scale* part of assumption A2 holds; and the lab's two-AWG scripts store `f_0` as the mean of F and
  F + 31 Hz where training stored F (window 2 bins off, median 1.0% in dose, T0.5b).
- Models exported as predictive-quantile tables, `matlab/delivery_models.json` (4,000 replicates per grid point; schema 2
  since 12/11, models file `14ac93ca8b3e`). Against the frozen Mice 7–8 predictions: at most 0.25 points (M3a), 5.1 (M2).
- Stage 1, the Python replay window: built and tested offscreen. **No person has looked at it yet.**
- Stage 2: pop-up and decider, 51 MATLAB checks pass (`run_checks`, ~30 s; 7 of them BubbleBeat's, 3 the retrain path). The decider returns the lab decider's voltage on
  every burst of Mice 7 and 8, writes only its own `NMDose*` fields, stores the same dose as Python (to 1e-15), and also ran
  around the lab's own `ScopeTool_Decider.m` on made-up spectra.
- **Stage 2b (12/10): the lab's own controller ran here, with the scope, AWGs and motor emulated** (`scripts/newscopetool_trial.py`
  → `results/online_dose/newscopetool_trial.json`; `matlab/harness_only/newscopetool_trial/README.md` lists every stand-in).
  SONICATE, `getDummys`, the per-target timer, `sonication_data`, our decider, the hook, the pop-up and SaveAll are the lab's
  code on Mouse 7's recorded spectra. Six presses with six different baselines: stored doses equal the formula (5e-16). One
  press over six targets with `NMmaxDose` 0.437: three targets end at the first burst at or above it and the press goes on to
  the next target, so `status = 4` ends the target, not the press. The saved file passes `matlab/check_session_file.m`.
- **The critique** (`docs/newscopetool-integration/implementation-review.md`) was answered point by point in `review-response.md`. Both were deleted 12/11; they are in git commit `be51d5e`.
  One point was wrong (2A, above); the rest held. Done: baselines per target (the old engine rebuilt the first target's dose with
  the second press's baseline), each target's baseline recorded by the decider so the pop-up recovers mid-session, a one-file
  check for the lab PC, the pop-up's reference menu, scrolling table, stop tag and export folder, a clear message on a MATLAB
  without `jsondecode`. Declined for now: an 8-mouse model export (a modelling decision).

**Found on the way** (from `review-response.md`, git commit `be51d5e`; the lab-code items are for the lab and not changed):
- The lab's own `ScriptTemplate_H3.m` samples at 6.25 MHz × 187,500 (23.84 Hz bins) with 10 zero-volt bursts; training was
  5 MHz × 150,000 with 5. The guard shows no number there. The lab decides which to run.
- `NewScopeToolStart` runs `warning off` for the whole session (our two messages now print in red when warnings are off). On
  R2026b the lab's `for a=1:size(X)` loops (7 places) and the SaveAll screenshot fail; the controller needs the Statistics
  Toolbox; with one AWG `sonication_data` reaches `error('NATHAN NEEDS TO CODE THIS')`.

**Not met, not done, or only emulated:**
- **Rule A3 is not met** (median 0.065 in log dose against 0.05, at most 0.23 against 0.15; 1.2 points of GFP+ median, 5.7 at
  most, against a ~62-point band) but it now concerns only targets that share a press's baseline: `getDummys` runs before the first
  target of each SONICATE press, not once per session. **Whether the lab fires one target per press is a question for them.**
- The PicoScope and AWG drivers, a real FFT, Windows, the lab's MATLAB release and the lab's own settings never ran; the
  trial's devices are stand-ins and its acquisition is training's. Whether a decider chosen by name survives the controller's own
  re-initialise is read, not run.
- Dropped on 12/11: Stage 3, a run on the lab PC (the lab cannot be reached for it). Still open, for the lab or a person:
  the lab's review and sign-off of the hook and the decider, a person's look at the windows, and `check_session_file` on
  one real saved session (the live acquisition settings).
- BubbleBeat's levels in the trial came from the lab's decider on Mouse 7's harmonic band and an emulated floor (the wideband
  band is all floor there: `NMCavWB` 0, sync 0). That shows the code path, not that NewScopeTool's levels match the older
  controller's (A23).
- The opt-in dose stop (`parameters.NMmaxDose`, off by default) has been replayed and, in the trial, run inside the lab's
  controller with emulated devices. Nothing supports any particular limit. It stops on dose, not delivery. Do not arm it on an
  animal before the lab has reviewed it.

## Since 11/29 (evening)

- **Simplification, tiers 1–2 (git tag `pre-simplification-2026-11-29`).** Python 18,718 → 16,100 lines (−2,618), plus a duplicate doc,
  two notebooks and 2.7 GB of unused environments. Removed: the 3D reconstruction (`fus/reconstruct.py` and its two
  scripts), `mouse02_dose_vs_coverage.py`, the 15-feature screen (its script; `fus/features.py` is cut to `burst_bands`,
  which `bml.cache` uses), `bml/encoder.py`, `bml/learners.py` and seven exploratory scripts, the Cellpose comparison
  (`run_cellpose.py`, `compare_models.py`, `view_crop.ipynb`), `docs/bubblebeat-and-bubblegps.md` (a byte-identical copy of
  `final_model/README.md`), the undocumented `01_mouse01_target_regions.ipynb`, and the Cellpose and CPU StarDist
  environments. Results folders stay as records and say where their code went. **Kept on purpose, against the first
  proposal:** `docs/mouse01-dose-delivery.md` and `mouse01_dose_vs_coverage.py` (the doc holds the assumptions table A1–A15
  that AGENTS.md points at), `segmentation_alpha/export_figures.py` and the 1.1 MB pilot CSV (they made and backed the
  README's tagging figures; the whole folder was then removed 12/11 at wrap-up, in git commit `925bdac`), and the two pre-registered exploratory tests (`exploratory_collapse_test.py`,
  `exploratory_events_test.py`). Recover anything with `git show pre-simplification-2026-11-29:<path>`. **Tier 3 is open** (Next steps).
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
    exploratory `bml.encoder` and `bml.learners` (both since removed). `bml.run` stays at Mice 1–6 by design.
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
  (BubbleGPS) over 8 mice, and an "external" check on Mice 7–8. A review on 11/29 (agent; the feature-selection
  check is saved as `final_model/nested_check.py`, the other checks used scratch scripts):
  - **What holds up.** dz7/dz8 correlate +0.41 with the dose-adjusted residual (N = 47). They are the
    top two of the 8 screened features in Mice 1–6 alone (+0.42, +0.40), come out +0.40 and +0.49 in
    Mice 7–8 alone (n = 12), are positive in 8/8 mice, survive a min-p correction for the 8-feature
    screen (p ≈ 0.01; 0.06 on Mice 1–6 alone), and are not a burst-count proxy (partial r +0.39).
  - **Nested selection check** (`final_model/nested_check.py`; design fixed before the first run; results in
    `results/nested_check_{A,B}.csv`). Within-mouse RMSE, leave one mouse out, with the feature chosen inside the
    training folds: dose only 0.910 → 0.851 (gain +0.059). Permutation p 0.047 over `final_model`'s 8 features
    (survives, barely), 0.066 over those plus the 33 earlier level/shape features (inconclusive by the rule written
    in advance), 0.146 over the 33 alone (no gain, as on 11/18). dz7 is chosen in 6 of 8 outer folds, dz8 in the
    other 2. Chosen from Mice 1–6 alone among all 41, dz8 ranks first (dz7 second) and improves both held-out mice
    (Mouse 7 0.947 → 0.849, Mouse 8 0.849 → 0.780); the earlier family's pick gets worse in both. Selection costs
    about 0.014 here (0.837 on the data it was chosen on, 0.851 chosen blind), against 0.110 for the earlier
    family. **Not tested:** the model-form search (M6–M13), ridge settings, `u3` and the site prior; and dz
    entered the pool because it had been flagged after looking at all eight mice.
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
  - **Controller-confound check (11/29, late evening).** The `dz7`/`dz8` signal is largely a proxy for
    wideband safety-interlock events and voltage-ramp co-variation, not steady-state burst-to-burst sync.
    The binary `interlock` flag (`9/47` targets) correlates with `dz7` (+0.597), `dz8` (+0.659), and the
    within-mouse dose-adjusted residual (+0.400, p 0.005; interlock targets over-deliver by +0.72 logit vs.
    −0.17 for non-interlock). In 8-fold LOAO, `dose + interlock` alone gives within-mouse RMSE 0.830
    (beating `dose + dz7`'s 0.837), and controlling for `interlock` drops `dz7`'s partial r to +0.237
    (p 0.109). On post-ramp bursts with `wb < 0.1`, `corr(HH, WB)` collapses to r +0.166 (p 0.265);
    controlling for drive voltage `volt_t` burst-by-burst gives r +0.192 (p 0.195, LOAO within-RMSE 0.904
    vs. 0.910 dose-only); first differences give r +0.222 (p 0.134, LOAO within-RMSE 0.908). Uncentered
    `z7`/`z8` (online-feasible) preserves within-mouse RMSE (0.837/0.851) but worsens total LOAO RMSE
    (1.190/1.258 vs. 1.176 dose-only). Updated `final_model/README.md` and `SPEC.md` accordingly.
  - **Treat it as a candidate.** A real test needs new mice with predictions frozen before any tissue
    arrives, as for 7–8. Mice 9–12 (AAV9, the same 06-16 session) have recordings in the zip; ask the
    lab whether they will be imaged.
- **Tests:** `tests/` 54 pass, `final_model/` 31, `burst_ml/` 63. `burst_ml` was 57 of 58:
  `test_35_sonicated_targets` failed because `bml.data.load_design()` had no mouse filter and
  returned eight mice. It and `load_labels()` now default to Mice 1–6 (`PREREGISTERED_MICE`);
  `mice=None` gives all, and both are tested.
- **Disk: 12 GB free (98%); 16 GB after deleting exports, 18 GB (96%) after removing the two pilot environments.** Raw histology 88 GB, the acoustic zip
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

Dated entries from before the evening of 11/29 (the morning's lab email and re-measure, and everything back to 9/30)
were removed from this file on 11/29. They are in git: `git show pre-simplification-2026-11-29:notes/current.md`.

## Results at eight mice (43 sections; 11/17 zones, re-measured 11/29; Mice 7–8 added 11/29)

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

## What exists and is trusted

| Piece | State |
|---|---|
| `src/fus/extract.py` | Python port of `nt_ExtractHarmonicData.m`. All 138 targets of mice 2–24 match the lab's sheet to 4 dp (`docs/acoustic-extraction.md`) |
| `src/fus/histology.py` | `.vsi` → per-target GFP coverage. ROI r = 1.0 template mm (1.74 mm diameter on tissue). `export --prefix/--series`; `measure --orientation` uses finetuned shapes where saved (since 11/29), `--template-only` for circles |
| `src/fus/orientation.py` | napari: `annotate` (centre, front, notch side) and `review` (✓/✗). Each window writes only its own fields |
| `src/fus/rois.py` + `data/roi_locations.csv` | Hand-finetuned T1–T6 shapes per section. **All kept sections of Mice 1–8 finetuned** (Mice 1–6 re-finetuned 11/17, measured 11/29) |
| `data/section_orientation.csv` | 70 rows for Mice 1–8, clicks on all 43 kept sections. Review ✓ on every kept section of Mice 3–6; **none on record for Mice 1–2 or 7–8**, and no exclusion reason for Mice 7–8 (Open 0, 1) |
| `src/fus/cells.py` | **Pipeline B**: per-ROI cell count and GFP+ fraction. Run on every kept section of Mice 1–8; ~1–1.5 min per section on `.venv-stardist` (git-ignored; `docs/gfp-cell-tagging.md`) |
| `src/fus/archive.py` | Reads recordings straight out of `data/acoustic/US_Data.zip` (48.6 GB, all 24 mice). **The only copy — don't unpack it** |
| `notebooks/ingest_new_histology.ipynb` | Per-animal workflow: export → orient → measure → review |
| `scripts/finetune_rois.py` | napari: move and resize T1–T6 on every kept section of every mouse in one window (`--mouse N` for one); writes `data/roi_locations.csv` |
| `scripts/leave_one_out.py` | Sensitivity of the pooled result: drop each mouse, then each target (the top-k section script is gone) |
| `scripts/mouse_effect.py` | Within-mouse trends, each mouse's level (shared-slope fit), and levels vs the shared treatment's acoustics → `results/histology/mouse_effect/` |
| `tests/` | 274 tests (5 need MATLAB and skip without `FUS_TEST_MATLAB=1`), passing (`final_model/` 31; `burst_ml/` 63, not re-run 12/11) |
| NewScopeTool readout: `src/fus/online.py`, `replay.py`, `readout.py`, `matlab/`, `scripts/dose_parity_check.py`, `export_delivery_models.py`, `export_replay_mat.py`, `sim_delivery_popup.py`, `install_newscopetool_readout.py`, `check_training_fft.py`, `newscopetool_trial.py`, `export_delivery_training_table.py`, `fit_delivery_model.py`, `final_model/retrain.py`, `src/fus/modelfile.py` | Built and checked on replayed sessions, and run in the lab's controller with emulated devices (Since 12/09). **Not run on the lab PC (no such stage is planned since 12/11), not reviewed by the lab, not for live use** |
| `burst_ml/` | Pre-registered burst-level models. Own environment `burst_ml/.venv` (jax, numpyro). Per-burst cache in `burst_ml/cache/` (git-ignored; rebuild with `.venv/bin/python -m bml.cache` from `burst_ml/`, reads the zip). Full run `.venv/bin/python -m bml.run` (~20 min; re-run 11/29); 63 tests; `bml.data` defaults to Mice 1–6 (`PREREGISTERED_MICE`) although the labels file holds 8. `bml/external.py` + `plan_external.md`: frozen Mice 1–6 fits and committed predictions for Mice 7–8, scored once on 11/29 (results and deviations in the plan) |
| `final_model/` | **Exploratory, post hoc** (11/29): BubbleBeat/BubbleGPS vs 2nd-harmonic AUC, LOAO on Mice 1–8; 31 tests. Not pre-registered (Since 11/29 (evening)). `nested_check.py`: does the sync gain survive selection (supports the feature choice only). `live.py` (12/10): the causal refit the readout runs (above) |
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
7. **The 11/18 meeting isn't written up.** The meeting notes file's "Notes from the meeting" was
   empty and `notes-for-next-time.txt` had four lines (variability of the shared treatment's
   acoustics across mice; latent space, done 11/18; Paxinos atlas; smaller templates with Z).
   What was decided on the cross-animal measure, the section rule and the hand count isn't
   recorded. (Those local, untracked notes were moved to the Trash on 12/11 with the other meeting notes.)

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
- **The StarDist environment is `.venv-stardist/` at the repo root** (git-ignored, what `fus.cells` uses; build commands in
  `docs/gfp-cell-tagging.md`). The pilot folder `segmentation_alpha/` and its old environment were deleted 12/11 (git commit `925bdac`).
- **Pipeline B scores are fold over the slice's background**, not the pilot's 0.0575 percentile
  scale.
- **Disk is tight (~18 GB free, 96% full, after the 11/29 cleanup).** Exports are ~0.4 GB per section
  (19 GB for all eight mice); full-resolution exports are ~7 GB each; a new mouse is 8–17 GB raw. Delete
  full-resolution exports when done.
- **Use `.venv/bin/python`**: system `python3` is 3.9.
- **Agents here are text-only**: any regenerated figure needs a human to look at it.

## Open items, if someone continues (in the order I would do them)

**Now:**
- **NewScopeTool readout (finished as far as it can be without the lab; no lab-PC stage since 12/11):** a person looks at the Stage 1 window
  (`.venv/bin/python scripts/sim_delivery_popup.py --mouse 7`) and at the MATLAB pop-up (`sim_replay_newscopetool` with
  `'OpenWindow', true, 'Visible', 'on'`; see its help). Handing the lab `matlab/` and the specs (the hook patch and the
  decider), with the questions collected in
  `docs/lab/correspondence.md` (settings for the 837 kHz setup, FFT scaling, whether a custom decider name survives the
  controller's re-initialise, `status = 4`, per-target baselines), is for whenever it can be sent; nothing in the project waits on a reply.
  - **The real controller on this Mac: done (12/10, Stage 2b).** It ran with a scratch copy of `NewScopeTool/` and emulated
    devices, as the 2XD computer; the Windows-only device code, Image Processing and Statistics Toolbox functions have stand-ins
    (`matlab/harness_only/`), and R2026b's colon rule is met in 7 places of the copy. The lab's folder is untouched. Re-run:
    `.venv/bin/python scripts/newscopetool_trial.py` (needs `scripts/export_replay_mat.py` once).
  - Questions to put to the lab (collected in `docs/lab/correspondence.md`): one target per press or several; which computer,
    script and acquisition (5 MHz × 150,000 as training, or 6.25 MHz × 187,500); the MATLAB release and toolboxes; add
    `parameters.NMDoseF0 = AWG.AWG1.Frequency` to the two-AWG script; run `check_session_file` on one saved session.
- **Mice 7–8: exclusion reasons and review ✓** (Open 0), then fill in `plan_external.md`
  Deviations 1–2. The external result can't be cited cleanly until they are done.
- Look at the regenerated figures before showing or citing them (Since 11/29 (evening), last bullet).
- Write up the 11/18 meeting (open 7) while it can still be remembered.
- **Simplification, tier 3:** `rank_sections.py`, `top_k_sections.py` and `section_quality.csv` are already gone from the repo (the rows
  that mention them below are history); `final_model/` stays, since the readout's default model is built from it. Still open: fold the method docs (`ground-truth-spec`,
  `histology-pipeline`, `decisions/001`, `gfp-cell-tagging`) into the manuscript's Methods.

**Analysis left open (was planned for 11/30 and not finished; now Mice 1–8):**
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

**Write-up** (the draft is in `docs/manuscript/`). On current data the paper can claim:
- a validated pipeline (once the hand count is done);
- a consistent within-animal dose–delivery relationship in eight animals;
- a calibrated leave-one-mouse-out baseline (log dose with a per-mouse offset);
- a pre-registered null for burst-level features, replicated on two new mice;
- a pre-registered external test on two new mice from another surgery day (scored 11/29, with the
  deviations stated);
- `final_model` as an exploratory candidate, labelled as such.

It is not a controller that hits a delivery target in a new mouse. Say that in the design
section rather than presenting it as a shortfall.
