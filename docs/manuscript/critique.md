# Critique of the draft manuscript

**Subject:** [`manuscript.tex`](manuscript.tex), draft dated 2026-12-03. Read in full on 2026-12-06 and
checked against this repo's own records. The manuscript itself is untouched.

**How to read this.** Line numbers are lines of `manuscript.tex`. Each point says what the draft claims,
what the repo or data show (with the file), and a fix. **A** = changes what a reader should believe.
**B** = a stated fact is wrong, stale or missing. **C** = polish. Numbers marked **†** are my own quick
re-derivations from committed CSVs; none is saved as a script (recipes at the end). I can't see images, so
none of the eight figures was checked, only what their captions assert.

## Bottom line

The result the paper rests on is real: within an animal, more second-harmonic dose goes with more GFP+
cells, and that held in two new animals. The problem is that the draft claims more than that, and in
several places states something the repo's own records contradict. The measurement is described as
GFP-blind (it isn't), and the cell-level endpoint is treated as established although the validation the
project pre-registered for it has not been run. The external test is described as validating a
hierarchical model, but a no-dose model passes the same coverage checks and a pooled model scores slightly
better. The interlock audit concludes more than its statistics allow, and its mechanism text contradicts
the recordings. Several Methods facts are wrong or missing (coronal sections, goal range, AAV timing). None of this
needs new animals: most of it needs a re-run, a reworded claim, or a number copied from a CSV that already
exists.

## What holds up

- **The headline numbers reproduce** from committed files: pooled r +0.622 and ρ +0.688 over 48 targets,
  the eight per-animal r's, the within-mouse slope 1.50 and r_rm +0.69 (df 38), 9 of 47 interlock targets,
  and the audit's correlations (+0.413, +0.597, +0.659, partial +0.238, residual +0.72 vs −0.17)†.
- **The dose–delivery relationship is robust.** Positive in 8/8 animals; a bootstrap that resamples whole
  mice gives a pooled-r 95% CI of [+0.45, +0.79]†; on Mice 7–8, predicted and observed medians correlate at
  r = 0.85†.
- **Freezing the fits and predictions before the scans arrived, scoring once, and listing deviations** is
  the strongest part of the paper. The exploratory section is labelled exploratory.

---

## A. Problems that change what a reader should believe

### A1. ROI placement is described as GFP-blind; the code says it isn't

- **Draft:** l.72 argues orientation can't come from GFP because that would leak the outcome into ROI
  placement. The Fig. 1 caption (l.138) says the ROIs were "placed via human orientation clicks without
  fitting to GFP."
- **Record:** every measured ROI is a hand-finetuned shape (all 43 sections), moved in napari with the GFP
  image on screen. `src/fus/rois.py:14`: "Hand placement uses the GFP image, so a target can be pulled onto
  its own signal; the review step and `scripts/benchmark_mouse01.py` are the checks." The benchmark is
  Mouse 1 only. A review ✓ is on record for 18 of 43 kept sections (Mice 3–6)†; 25 (Mice 1, 2, 7, 8) have
  none. The one sensitivity run (Mice 7–8, pixels only, after scoring) found a single finetuned ROI
  (`img07_s0` T4, 0.93 radius from template) reading 0.402 against 0.058 at the template position, enough
  to flip the sign of Mouse 8's pixel T1-vs-T4 contrast. Pipeline B was never re-run on template circles
  (`burst_ml/plan_external.md`, Deviation 4).
- **Why it matters:** this is the one route by which the headline correlation could be partly manufactured
  by the measurement. The draft doesn't say whether whoever placed the zones knew each target's dose.
- **Fix:** say plainly that finetuning used the GFP image, and who placed zones. Run both pipelines on plain
  template circles for all eight mice (A has `--template-only`; B needs the option the plan said was
  missing) and report pooled r, β1 and the external score both ways. Have a second person re-place zones
  from DAPI/NeuN with GFP hidden, on a subset. Plot each ROI's displacement from template against dose.
  Finish the review ✓ on the 25 unreviewed sections.

### A2. Pipeline B is declared primary against the project's own rule, and its cut-off was set on one crop

- **Draft:** l.125 "serves as the primary biological outcome"; the abstract speaks of "neuronal
  transduction"; Limitations (l.336) says B was "visually verified" and a hand count hasn't been done.
- **Record:** `docs/decisions/001-delivery-endpoint.md:175-181` pre-registered the rule: adopt B only if a
  blinded hand count gives GFP+ F1 ≥ 0.85 and is equal in plume core and edge; otherwise A is primary. The
  count has not been run (same file, lines 10 and 17). The 4.05× cut-off is "the log-Otsu split of the fold
  score on the same 3 mm pilot crop" of one Mouse 2 section, chosen after seeing the histogram
  (`docs/gfp-cell-tagging.md`, Caveats). On that crop the strict (linear Otsu), production and permissive
  (reference) cut-offs call the 0.5–0.87 mm ring, which holds 73% of the cells inside an ROI-sized radius
  (3,948 of 5,379), 24%, 56% and 88% GFP+ respectively. So
  every absolute percentage in the paper (59.4% and 59.6% "of neurons", the 7–36% levels, the predictive
  intervals) rests on one cut-off with no sensitivity analysis. The same doc says only about a third of
  core neurons stood out from their surroundings, so the call partly reads neuropil brightness. "Visually
  verified" has no counterpart in the docs, which say "No ground truth yet." Pipeline A's k = 5 is also
  marked provisional (`docs/histology-pipeline.md:89`).
- **A↔B r = 0.97 is not validation.** Both read the same TRITC channel in the same ROIs. The Mouse 1
  control isn't an independent negative control either: the fold-over-background rule was adopted because
  the earlier threshold tagged 5–14% of it (`docs/gfp-cell-tagging.md`).
- **Fix:** do the hand count (it is the decision's own test), or call B a provisional "anti-GFP-positive
  NeuN+ cell fraction", make A (r +0.66, no cell cut-off) co-primary, and drop "transduction of X% of
  neurons". Add a cut-off sweep (say 3×–6×) for the pooled r, β1 and the external predictions.

### A3. Clustered data are described as if independent, and two statistics select on the outcome

- **p-values.** l.125 gives r = 0.97, p < 10⁻¹⁵⁰ over 258 ROIs (nested in 43 sections in 8 animals, one
  channel). l.143 gives the pooled p = 2.4 × 10⁻⁶ over 48 targets from 8 animals.
  `results/histology/slices/README.md` itself says "p-values are optimistic: they treat targets as
  independent." Report the mouse-level CI† and drop the p-values.
- **"Within every animal r = +0.62 to +0.95"** (abstract, l.143). That is the linear-scale r and it includes
  Mouse 1's zero-dose control; without it Mouse 1 is +0.46†. On the model's own logit–log-dose scale (47
  sonicated targets) the per-mouse r's run **+0.41 to +0.88** (`results/histology/mouse_effect/README.md`).
  With six targets each, only Mice 2, 3 and 8 are individually distinguishable from zero†; the same README
  warns r = 0.7 has a 90% interval of roughly 0.1–0.95. The real evidence is 8/8 same-sign slopes; say that.
- **"28/28 clear slices" (A), "27/28" (B)** (l.125). "Clear" means slice-mean pixel coverage ≥ 0.2, "a
  cutoff chosen after looking at the data", which flags 15 slices (slices README). It selects on the
  outcome. The all-slice figures are 38/43 and 37/43, median ρ +0.49 for both. Report those.

### A4. The external test is weaker than presented, and the checks that "passed" don't discriminate

- **Criteria are lenient and unstated.** `burst_ml/plan_external.md:54-64`: P1 and P3 are "supported if
  positive in both mice"; P2 is "calibrated" if ≥ 9/12 are inside the 90% intervals. The draft (l.104,
  l.229–233, Table 5) gives the numbers but not these rules, so "Supported" reads like significance. The
  Δelpd values (+1.24, +3.38) carry no SE.
- **Coverage doesn't separate dose from no dose.** Committed `external_m7_m8/calibration.csv`: the dose-free
  M1 also gets 12/12 inside 90%, 7/12 inside 50%, mean PIT 0.51. M3a's 90% intervals have a median width of
  62 percentage points† (M1: 69) on outcomes spanning 1.5–59.6%. "Calibrated" is true and nearly
  uninformative. Report interval width or an interval score, and M1's coverage beside M3a's.
- **The hierarchy isn't what was validated.** M2 (pooled log-dose, no animal offset) beat M3a in both
  held-out mice (+0.51, +0.22 elpd; `external_m7_m8/comparison.csv`) and lost to it by only 0.94 SE in
  Table 4. Yet the abstract and conclusion (l.42, l.342) credit "a hierarchical animal offset". M2 is
  missing from Table 5. The data support log-dose; they don't choose between pooled and hierarchical.
- **Two mice, one other day.** l.55 asks about generalization "across animals and days", l.321 says
  "confirmed prospectively … across surgery days", and l.236 says "no surgery-day shift". The plan's own
  S4 reads "No claim from two mice." Say "one additional cohort".
- **Absolute accuracy is better than the elpd numbers show, and the paper should say so.** On Mice 7–8,
  M3a's median predictions have RMSE 10.8 points and MAE 9.2, against RMSE 20.3 for the no-dose model†.
  But both new mice sit within about 0.6 σ_a of the Mice 1–6 average level (−1.39 and −1.53 logit vs
  β0 = −1.19, σ_a = 0.61), so some of that is luck. The expected error for an arbitrary new mouse is the
  8-fold LOAO figure (17.0 points, logit RMSE 1.18, R² 0.37; `final_model/README.md`), which appears only
  for the post hoc baseline (l.260). Give both, for M3a, in the abstract; `ARCH.md` names "preliminary
  predictive accuracy of the baseline model" as the deliverable.
- **"Pre-registered".** It is a local git commit (`15d495f`) scored by its author: good for "frozen
  predictions", not a registry. The plan's two pre-scoring conditions (exclusion reasons, review ✓) were
  not met, 13 of 22 Mice 7–8 sections were excluded (59%), and "none of which were ever clicked or
  measured" (l.104) is, per the plan, "inferred from the outputs; nothing records when each decision was
  made." The draft says two deviations; the plan lists four.

### A5. T1 < T4 is presented as a replicated finding; the repo says it is one exploratory pair of six

- **Draft:** l.181, l.186, l.236, Table 5, and the abstract's "concrete leads".
- **Record** (`results/histology/region/README.md`, Caveats): the lab raised these contrasts after looking
  at these same animals' images, so agreement in Mice 1–5 "is not independent". Only Mouse 6 (an
  uncommitted prediction, `notes/current.md`) and Mice 7–8 (pre-registered) are out of sample: three mice,
  not "7/7". Six region and pair tests per measure were run uncorrected. **T2 > T5 is as significant as
  T1 < T4** (cells p = 0.049, pixels 0.029, against T1 < T4's pixels 0.077) with the opposite left–right
  sign, and T3 > T6 holds in 6/7. The draft reports only the pair that fits.
- **S3 was two contrasts** (`plan_external.md:75-79`). T6 < T3 failed in Mouse 7 (−0.61, "not as
  predicted", `verdicts.csv`). Table 5 and l.236 report T1 < T4 alone; 3 of 4 came out as predicted.
- **Unmentioned confounds:** the AAV goes in after the last sonication (`burst_ml/README.md:93`), so T1's
  opening is oldest at injection (median 3.5 min between sonications); Mouse 2's head was rolled
  (right-side targets higher, `docs/mouse01-dose-delivery.md` A8), so left vs right samples different
  depths; sections sit above the focal centres (B12). On Mouse 8 the pixel contrast flips sign with
  template circles, and the scored cell contrast (+0.64) can't be re-checked.
- **Fix:** present it as hypothesis-generating, show all pair tests, give the clean-mouse count, and drop
  "persisted" and "specific stereotactic pair difference".

### A6. The interlock "audit" doesn't overturn what the text says, and its mechanism contradicts the recordings

- **No committed code.** `grep -i interlock` over `final_model/*.py` and `final_model/results/*.csv`
  returns nothing; `notes/current.md` says the audit used scratch scripts. `AGENTS.md`: numbers quoted in
  docs come from committed CSVs. I could re-derive the headline numbers in about twenty lines†, so they are
  real. Script them and write Table 7 to a CSV.
- **The proxy claim isn't identifiable.** l.287–289 says controlling for `interlock` cuts Δz7's partial r
  from +0.413 to +0.237 and concludes Δz7 is "largely a proxy". The reverse partial (interlock given Δz7)
  is +0.208 (p = 0.165)†, attenuated just as much. They correlate +0.60; at N = 47 with 9 events the data
  can't say which stands in for which. "Overturned" should be "not separable".
- **"Collapsed" is within noise.** The WB < 0.1 correlation r = +0.166 has a 95% CI of [−0.13, +0.43]†,
  which contains the pre-subsetting +0.299 and +0.413. Subsetting to fewer bursts also makes each target's
  correlation noisier, which attenuates r on its own. Show CIs.
- **Multiplicity.** p = 0.005 is for a flag chosen after Δz7/Δz8 were picked out of 8 (nested check: 41)
  features on the same 47 targets. A within-mouse permutation gives p = 0.014†. Call it post hoc.
- **Mechanism (l.324).** The draft says interlock targets had "truncated" AUC and "(ii) cutting the
  sonication early halts harmonic accumulation." The EDA (`results/acoustic_eda/README.md`) documents the
  interlock as *lowering the goal* after a few over-threshold bursts (2–5 bursts, goal down 0.05–0.11 for
  the nine imaged targets), and all nine ran their full programmed burst count (stored − programmed =
  12–15, like the rest)†. Eight of the nine ran at goals ≥ 0.85, and their mean dose is 1.85 against 0.97 for the rest†. I checked whether
  +0.72 is just dose curvature: the interlock term survives a quadratic log-dose term (p = 0.003)†, so
  don't claim that either. `final_model/README.md` §4 lists "are interlock targets deliberate
  high-cavitation or an unwanted regime?" as a question to put to Dr. Todd; l.324 answers it by assertion.
- **The "wideband" monitor** is a 2.2 kHz window at 1.700 MHz, 26 kHz above the harmonic
  (`docs/acoustic-extraction.md`); `final_model/SPEC.md` calls it the "upper sideband monitor". A
  harmonic–monitor correlation could come from window leakage or common gain drift (noise-floor CV 6–7% per
  session). The audit tests neither. Use one name for the channel and say what was ruled out.
- **Framing.** The study has no safety histology, so "efficacy marker or damage marker" is unknown. Keep it
  out of the title-level claims.

### A7. "Dose" is mostly prescription, and the paper never shows the emissions add anything to it

- The title and abstract claim a mapping from *acoustic emissions* to delivery. `results/acoustic_eda/
  README.md`: log dose ~ log bursts + goal gives R² = 0.77. A reviewer's first question is whether the PCD
  adds anything over what was programmed or transmitted.
- My quick check†: within-mouse r (centred logit delivery vs centred log predictor, 47 targets) is **+0.69
  for measured dose**, +0.59 for programmed bursts × goal, +0.51 for cumulative V², +0.47 for cumulative V,
  +0.39 for programmed bursts alone. So the emission does carry extra information, which strengthens the
  paper, but it isn't in the paper. Do it in the LOAO framework and add those rows to Table 4.

### A8. "No predictive power" over-reads a null from six animals

- **Draft:** l.40, l.42, l.191, l.342: burst features "add no predictive power"; "burst-record null
  replicated".
- **Record:** `burst_ml/README.md` Results: "the honest answer is 'no detectable difference at n = 35', not
  'no difference'": ρ = 1.33 (0.85–2.09), γ = −0.83 (−1.78 to +0.01). The Δelpd SE is √6 × the SD of six
  per-animal differences (`:77`), 0.6–1.4 elpd. Sub-, ultra- and broadband energy sit at 1.05–1.09× the
  noise floor in most bursts, so M5b tests bands that carry almost nothing in this regime. The "37 pairs"
  (l.65) are mostly cross-mouse; within the same mouse I count 5 such pairs in Mice 1–6 and 9 in Mice 1–8†
  (41 and 75 overall; I can't reproduce 37).
- **No common yardstick:** the exploratory section (l.260) treats a post hoc +3.9 ± 2.8 elpd from
  burst-derived features as noise, while the burst-model section (l.191) treats about +0.4 as a null. Report 90% intervals on each Δelpd and say "no
  detectable improvement; gains up to about X can't be excluded".

---

## B. Stated facts that are wrong, stale or missing

| # | Draft says | Record shows | Source |
|---|---|---|---|
| B1 | "Coronal" scans (l.70), "coronal section" (l.131) | Sections are horizontal; the repo flags "coronal" as wrong | `docs/histology-pipeline.md:69` |
| B2 | Goal 0.4–1.5; bursts 55–450, median 100; 37 pairs (l.65) | A 6 × 6 grid: goals 0.55–1.05, programmed bursts 45/60/90/120/180/240 (stored +12 or +15), plus Mouse 1 T1 = three sonications. "55–450" and "37" are Mice 1–6 figures from the `burst_ml` cache (35 targets), listed under "re-derive before citing", not the 47 imaged targets | `results/acoustic_eda/README.md:8`, `notes/current.md` "Findings that exist only here" |
| B3 | Mice "receiving systemic microbubbles and AAV9-GFP" (l.65) | AAV by tail vein after the last sonication; 7.6e12 vg/kg is from Mouse 2's summary and assumed for the rest; neither appears in the draft | `README.md:85`, `burst_ml/README.md:93`, `docs/lab/README.md` |
| B4 | NeuN = CY5 for all eight (l.70) | Confirmed from the lab's summary for Mouse 2; for Mice 7–8 inferred from channel names, and the protocol allows GFAP or S100β on CY5 | `docs/gfp-cell-tagging.md` Caveats, `plan_external.md` |
| B5 | β1 = 1.50, "≈2.8× odds per doubling", attached to the model proposed for deployment (abstract, l.178, l.327) | 1.50 is the centred-OLS slope over 47 targets (`scripts/mouse_effect.py`). M3a's own posterior is β1 = 1.09 (90%: 0.65–1.52), about 2.1× per doubling. No parameter table (β0, β1, σ_a, φ) is given | `burst_ml/results/posterior_summary.csv` |
| B6 | Mouse 1 control "1.0% GFP+" (l.65) | 41 / 3,221 = 1.27% in the current CSV; 1.0% predates the 11/29 re-measure | `results/histology/slices/cumulative_dose_delivery.csv` |
| B7 | Table 4 "pre-registered 6-fold LOAO" | The 11/29 re-run on re-measured labels (zones re-finetuned 11/17, after the first results; a Mouse 3 slice measured then dropped). First run: M3a vs M1 = 5.15 SE; now 3.91. Verdict unchanged, but say so | `burst_ml/README.md` Results; git `89f3caf` |
| B8 | "26.6% of total logit variance" next to the 7–36% unit-dose spread (l.178) | 26.6% is the raw between-mouse share of logit variance (dose not removed); 7–36% is a dose-adjusted level. Different quantities | `final_model/SPEC.md` §1 |
| B9 | Mouse 6 slope "≈0.2× the other animals" (l.178), in the logit paragraph | 0.2× is the raw-count slope. On the logit–log-dose scale Mouse 6's own slope is 1.00 (shared 1.50; Mouse 5 0.99, Mouse 7 1.02) | `results/histology/mouse_effect/README.md` |
| B10 | Limitations: review ✓ pending on 9 sections (l.336) | 25 of 43 kept sections lack a review. 27 of 70 sections in the orientation file are excluded, 2 with a reason†. Mouse 6's five exclusions are unrecorded; a Mouse 3 section was measured and then excluded. The draft gives kept counts but no imaged counts or rule | `data/section_orientation.csv`, `notes/current.md` Open 1 and 4 |
| B11 | Cross-animal measure is "primary" (l.125, Table 1) | The repo says it "has not been chosen formally" and is to be decided "before the write-up, not during". Say when and why it was chosen. Table 1 shows the no-control row for A only; B's is +0.61 / +0.67 | `notes/current.md` Open 3; slices README |
| B12 | "No region effect"; regions are thalamus / striatum / cortex (l.181) | Sections sit 1.7–2.7 mm deep, above the focal centres (2.9–3.7 mm, T3/T6 deepest), so "the tissue in a T3/T6 ROI may not be thalamus". Asked of the lab 10/20 and 11/01, still open. "Region" is the planned target, not verified anatomy, and a null from 46 targets needs a CI to mean anything | `results/histology/region/README.md`, `docs/lab/README.md` |
| B13 | AUC is "a sufficient summary statistic"; "two physical realities" (l.321) | None of vascular density, skull attenuation, bolus kinetics or AAV circulation was measured, and l.324 argues the statistic isn't sufficient | n/a |

**Missing from Methods** (a journal reviewer will ask): strain, sex, age; anaesthesia; microbubble agent,
dose and timing; burst length and pressures; survival time and fixation; antibodies and scanner settings;
ethics approval; a definition of "dose" (it is Σ baseline-normalised 2f-window area ÷ 10⁴, the lab's
spreadsheet unit, so "unit dose" is a convention and "7–36% at unit dose" is relative to it); and the
priors, sampler (NUTS, 4 × 1,000; max R̂ 1.009; one divergence) and fitted parameters of the model you
propose to deploy.

---

## C. Polish

- **Title and names.** The title is long and leans on "Pre-Registered" and "Closed-Loop Implications".
  BubbleBeat and BubbleGPS are never introduced in prose.
- **Code in prose.** File paths, "line 596" and `NewScopeTool` internals read like a README. I confirmed
  `ScopeToolController.m:596` does set `parameters.status=4` and line 399 breaks the loop on it, but the
  subsection is an engineering memo with no controller experiment behind it, and `NewScopeTool` is
  git-ignored lab code. Move it to a lab note or supplement, and check the lab is fine with citing internals.
- **"Seven hierarchical models"** (abstract): M2 has no animal effect, so not all seven are hierarchical.
- **Fig. 2 caption:** "rises monotonically" isn't true of r = 0.62 data. "Mouse 6 T6 was an outlier
  rather than a general plateau" is more than two high-dose points can show: they read 59.4% and 59.6%,
  right at M3b's frozen plateau estimate (pmax 0.59, 90%: 0.39–0.86), so S2 can't separate log-linear from
  a plateau near 60%.
- **PIT.** For discrete counts the plain PIT isn't uniform, and a mean PIT near 0.5 tests location, not
  spread. Use a randomised PIT histogram or an interval score.
- **Literature.** Six references, none on AAV delivery by FUS. `docs/literature/` already holds Thévenot
  2012, Kofoed 2021, Owusu-Yaw 2024, the Todd-lab AAV–FUS review and Aryal 2014; all are uncited, and the
  README credits Aryal as the origin of harmonic-based control. The novelty claim needs related work on
  cavitation dose vs delivery.
- **Back matter.** No data/code availability, ethics, funding, author-contribution or conflict statements.
- **Figures.** `notes/current.md` says no regenerated figure had been looked at by a person as of 11/29.
  Check all eight against the text, especially `pooled_gfp_fraction.png` and `region_delivery.png`.

---

## Suggested order of work

1. **Template-only runs for both pipelines on all eight mice, plus a cut-off sweep** (A1, A2). The results
   decide how strongly the rest can be worded. Finish the 25 reviews.
2. **Hand count, or demote B** (A2).
3. **Restate the statistics** (A3): cluster-level CIs, per-mouse r's on the model's scale, all-slice counts.
4. **Rebuild Tables 4–5** (A4, A7, A8): add M2, M1 coverage and widths, non-acoustic baselines, absolute
   RMSE for new mice, and 90% intervals on every Δelpd.
5. **Script the audit and reword it** (A6); **reword T1 < T4** (A5).
6. **Fix the facts** in section B, copying each number from its CSV.
7. **Trim the NewScopeTool subsection; add literature and back matter** (C).

**Questions only the lab can answer:** who finetuned the zones and what they could see; exact AAV and
microbubble timing; section depth and spacing (open since 10/20); whether CY5 is NeuN on Mice 7–8; written
reasons for the 25 unrecorded exclusions (the lab's QC sheet covers Mice 2–6 only); and whether interlock
targets are a deliberate regime.

---

## How the † numbers were made

All from committed files, 47 sonicated targets unless stated.

- **Per-mouse r's, pooled CI:** `results/histology/slices/cumulative_dose_delivery.csv`, `gfp_fraction` vs
  `dose`. Bootstrap resamples the 8 mice with replacement (20,000 draws). Mouse 1 without control drops
  the dose-0 row.
- **External accuracy and widths:** `burst_ml/results/external_m7_m8/scored_targets.csv`, models m1, m2,
  m3a: RMSE and MAE of `pred_median` against `frac`; width = `q95` − `q05`.
- **Predictor comparison:** `data/processed/acoustic/recordings.csv` summed per (mouse, position) for
  `cum_h2`, `programmed`, `goal` midpoints; `bursts.csv` summed over `volt > 0` for V and V². Centre logit
  delivery and the log predictor within mouse; Pearson r.
- **Audit:** Δz7 and Δz8 from `final_model/results/all_mice_trajectory_features.csv`; `interlock` is any
  recording at that (mouse, position) with the goal lowered (`recordings.csv`). Residual = centred logit −
  1.50 × centred log dose; partial correlations by residualising; permutation shuffles the flag within
  mouse (20,000). The dose-curvature check is a within-mouse OLS on centred log dose, its square and the
  centred flag.
- **Pair counts:** all pairs of sonicated targets with |Δdose| / max ≤ 15% and a stored-burst ratio ≥ 1.5
  (programmed bursts give 53 and 97).
- **Control and counts:** Mouse 1 T3 row of the same CSV (41 / 3,221). Review and exclusion counts from
  `data/section_orientation.csv`.
