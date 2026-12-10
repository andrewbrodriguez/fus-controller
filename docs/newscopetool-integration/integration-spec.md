# NewScopeTool Integration Spec — Live Dose & Delivery Readout (read-only)

> **Status:** Draft v2, 2026-12-09. v1 was checked against `src/fus/extract.py`, `burst_ml/` and the `NewScopeTool` source; §11 lists what changed.
> **Companion:** [local-simulation-spec.md](local-simulation-spec.md) (replay, tests, acceptance checklist).
> **Scope, Phase 1:** a **read-only** pop-up, `DeliveryPredictorTool.m`, that runs beside `NewScopeTool` during a sonication and shows the running 2nd-harmonic **dose** and what the dose-only models say about GFP+ delivery.
> **Not in scope:** using the number to change anything the sonicator does (§8), and the exploratory `BubbleBeat` / `BubbleGPS` models (§4).

---

## 0. What the readout can and cannot say

| Statement | Support | Source |
|---|---|---|
| Higher dose goes with more delivery within a mouse | Positive in 8/8 mice; Spearman ρ +0.49 and +0.83 on the two new mice | [`plan_external.md`](../../burst_ml/plan_external.md) (P3), [`notes/current.md`](../../notes/current.md) |
| Log-dose beats no-dose in a new mouse | elpd +1.24 and +3.38 over the no-dose model (Mice 7, 8) | `plan_external.md` (P1) |
| Absolute GFP+% in a new mouse | RMSE 10.8 points on Mice 7–8 (no-dose model 20.3; both mice's levels were inside the Mice 1–6 range). The expected error for an arbitrary new mouse is 17.0 points, R² 0.37. Median 90% band width: 62 points (M3a), 55 (M2), 69 (no dose) | [`scored_targets.csv`](../../burst_ml/results/external_m7_m8/scored_targets.csv) (computed 2026-12-09), [`final_model/README.md`](../../final_model/README.md) |
| **Not tested** | mid-sonication ("if stopped now"); AAV.CPP16 (Mice 13–24 have no tissue); carriers other than 837 kHz; controllers other than the one that made the recordings; doses outside 0.34–3.33 | §9 |

The manuscript's own reading ([`manuscript.tex`](../manuscript/manuscript.tex), Discussion) is that a controller built on this model can regulate cavitation dose and relative target rank, but cannot yet promise an exact %GFP+ in an unseen animal. The readout is built to say exactly that and no more.

---

## 1. How `NewScopeTool` runs a burst, and where the hook goes

`NewScopeTool` (Nathan McDannold's beta MATLAB controller; a local, git-ignored copy sits in `NewScopeTool/`) is a MATLAB GUI built around shared `global` structs (`parameters`, `niscope`, `handles`, `AWG`, `graphics`). Each burst runs inside `ScopeToolController('sonication_data')` (`ScopeToolController.m`, lines 536–637):

1. **Acquire** the FFT: `MyniScopeReadFFTnew(...)` (line 536). The magnitude spectrum, restricted to `parameters.FreqShowij`, is stored in `parameters.NMs(:, bigindex)` (557), with `T_in_Sonication`, `Burst_Number`, `Sub_Sonication_Index` and `NMVoltageHistory` alongside (561–564).
2. **Controller:** `feval(parameters.CONTROLLERNAME, bigindex, index)` (577), by default `ScopeTool_Decider.m`, computes `NMCavH2`, `NMCavWB`, `NMCavUH`, `NMCavSUBH` and returns the next voltage.
3. **Live plots** every `niscope.NAcquireBeforeUpdate` bursts (default 1, `ScopeToolDefaults.m:23`), lines 634–637:
   ```matlab
   if rem(parameters.index,niscope.NAcquireBeforeUpdate)==0 && graphics.NOADD==0;
       ScopeToolController('Update Live AE plots');
       ScopeToolController('Update Live Spectra'); drawnow limitrate;
   end
   ```

**The hook** is one new line between 636 and 637, after the existing `drawnow limitrate`:

```matlab
try; DeliveryPredictorTool('Update'); catch; end
```

The tool recomputes from `parameters.NMs(:, 1:bigindex)` whenever it is called, so a skipped call (for example `graphics.NOADD = 1`) loses nothing. It can be opened at any time, including mid-session.

**What the hook does not guarantee.** The sonicator is a MATLAB timer, `fixedRate`, `Period = parameters.Cycle` (1 s by default, `ControlTool.m:33`; halved if `interleave_low > 0`), with `BusyMode 'drop'` (`ScopeToolController.m:376–379`). `try/catch` stops an error from reaching the controller. It does nothing about **time**: a callback that overruns its period makes the next tick get dropped, silently. "Read-only" is therefore a design rule to be tested (§6), not a property we can assume.

---

## 2. Dose: one definition

The models were fit on `cum_2nd_harmonic_xlsx` ([`extract.py`](../../src/fus/extract.py) `cumulative()` :409, `to_dict()` :479; the labels' `dose` column; the identity is checked in [`burst_ml/bml/cache.py`](../../burst_ml/bml/cache.py)). For one recording:

1. `A_j` = the sum of the **linear** magnitude spectrum over the 2nd-harmonic window `W`: the 41 bins centred on the bin nearest 2·f₀ (±20 bins, ±381 Hz at df = 19.07 Hz). (`extract.py` also multiplies by df; it cancels in step 3.)
2. `B` = mean of `A_j` over the first 5 bursts, which are fired at 0 V.
3. `h_j = A_j / B`.
4. **dose = (Σ_j h_j over all bursts, baseline ones included) / 10⁴** = (5 + Σ over sonicating bursts of `h_j`) / 10⁴, because the five baseline bursts normalise to exactly 5.

There is no logarithm, no clipping at zero and no time integral. The training doses run 0.34–3.33 (35 targets of Mice 1–6, same range over all 47; [`cumulative_dose_delivery.csv`](../../results/histology/slices/cumulative_dose_delivery.csv)). A target sonicated more than once (Mouse 1 T1, three times) has the sum of its recordings' doses.

Live, per burst `k` of a target (MATLAB, with the session's `NMPREs` holding the zero-volt bursts that `getDummys` collects, `ScopeToolController.m:705–726`):

```matlab
[~,i0] = min(abs(parameters.f - 2*parameters.f_0));  W = (i0-20):(i0+20);
B      = mean(sum(parameters.NMPREs(W,:), 1));        % once, after getDummys
A_k    = sum(parameters.NMs(W, bigindex));            % linear magnitudes
dose_k = (5 + sum(A(1:k)) / B) / 1e4;                 % A(1:k): this target's bursts
```

### Why `NMCavH2` cannot stand in for dose

| | Project dose | `NewScopeTool` `NMCavH2` (`ScopeTool_Decider.m:51–62`) |
|---|---|---|
| Per-burst quantity | band-summed **linear** magnitude ÷ baseline | `20·(mean over band bins of log10 |S| − log10 fdivider) − Hcorrection`: **dB** of a mean of logs |
| Band | 2·f₀ ± 381 Hz | `unique([NMbandH2 NMbandH3])` at `FreqRatios(1:2)·f₀`, half-width `W1` (2000 Hz in `ScriptTemplate.m`, 900 Hz in `ControlTool.m`). `ScriptTemplate.m` sets `FreqRatios = [2 2 2.5 1.5]`, so "H3" is the same band as H2 unless a session changes it |
| Baseline | the target's own first 5 zero-volt bursts | one set per session (`getDummys` runs for the first target only, line 342); 5 bursts in `ControlTool.m:51`, 10 in `ScriptTemplate.m:31`; `fdivider` and `Hcorrection` (lines 740–747) |
| Accumulation | cumulative sum, ÷ 10⁴ | per burst. While control is on it sits near the goal (`NMHgoal`, `[10 12]` in the template): it is the **regulated variable** |

A dB value and a linear ratio are related by an exponential, not a factor of 20; a mean of logs over a band is not the log of the band's sum; and the baselines differ. The tool must recompute dose from `NMs`, as above, and ignore `NMCavH2`.

### Settings the dose depends on

Dose is a ratio of band-summed spectral magnitudes, so it can change with carrier, record length, window and FFT scaling even for the same physical exposure. The tool reads the requirements from `delivery_models.json` and **shows no prediction** unless: `parameters.f_0` is within 1% of 837 kHz; df = `parameters.f(2) − parameters.f(1)` is within 1% of 19.07 Hz; and at least 3 zero-volt baseline bursts exist in `NMPREs`. Whether the live FFT scaling matches the recordings' is a Stage 0 question (§7, §9 A2).

---

## 3. Models and the export format

| Dropdown entry | Input | Badge | Notes |
|---|---|---|---|
| **`M3a`** (default) | running dose | `DOSE-ONLY · TESTED ON 2 MICE` | logit p = β₀ + a + β₁·log(dose), a ~ N(0, σ_a); the pre-registered primary. The band covers the unknown mouse offset **and** the beta-binomial dispersion φ |
| **`M2`** | running dose | `DOSE-ONLY · TESTED ON 2 MICE` | pooled log-dose, no mouse offset. Scored slightly better than M3a on Mice 7–8 (elpd +0.51, +0.22; [`comparison.csv`](../../burst_ml/results/external_m7_m8/comparison.csv)); its band is narrower (55 vs 62 points) |

"Model info" shows the full test record, so the badge cannot be read as more than it is: 12/12 targets inside the 90% band (the no-dose model also scored 12/12, [`calibration.csv`](../../burst_ml/results/external_m7_m8/calibration.csv)), RMSE 10.8 points, expected error on a random new mouse about 17 points, AAV9 only, end-of-target dose only.

**Export (`scripts/export_delivery_models.py` → `delivery_models.json`).** v1 shipped posterior draws and had MATLAB sample from them. That cannot reproduce the frozen predictions, whose quantiles are Monte Carlo from a fresh animal effect and a beta-binomial draw per posterior draw ([`loao.py:74–91`](../../burst_ml/bml/loao.py)), and it omitted φ. v2 ships a **predictive-quantile table** instead, so MATLAB only interpolates:

- **Source:** the frozen draws in `burst_ml/results/external_m7_m8/frozen/` (1,000 per model: M3a `beta0, beta1, sigma_a, log_phi`; M2 `beta0, beta1, log_phi`; SHA-256 in [`provenance.json`](../../burst_ml/results/external_m7_m8/provenance.json)). Fit on Mice 1–6, 35 targets.
- **Table:** q05, q25, q50, q75, q95 of the predicted GFP+ fraction on a 200-point log-dose grid whose endpoints are the training range (0.342, 3.332). Same predictive as `bml.loao.predict` (a new animal's offset for M3a, a beta-binomial draw at `n_nominal` = 15,085), with 1,000 × 1,000 draws per grid point and a fixed seed. The Monte-Carlo error is recorded in the file.
- **Slope quantiles** of `beta1` (M3a: 0.650 / 1.095 / 1.516 at q05 / q50 / q95, [`posterior_summary.csv`](../../burst_ml/results/posterior_summary.csv)) for the relative readout below.
- **Metadata:** version, date, git head, draws hash, the dose definition above as text, `f0_hz`, `df_hz`, `n_baseline`, `half_window_bins`, `scale`, dose range.
- JSON is read with `jsondecode` (R2016b or later); write a `.mat` copy only if the lab PC predates that.

No sampling happens in MATLAB, so there is no random state and the bands cannot jitter. Parity between Python and MATLAB reduces to the same `interp1` (§7).

**Relative readout (off by default until the lab agrees).** Under M3a the mouse offset is shared by a mouse's targets, so the odds of a target relative to a chosen reference target are (D / D_ref)^β₁ with the offset cancelled, using only β₁'s quantiles. Mouse 6's slope was about 0.2× the others' (`notes/current.md`), so this assumes a shared slope. The reference is chosen by the operator once it has finished; in replay it is detected as in [`scripts/reference_target.py`](../../scripts/reference_target.py) (120 programmed bursts, goal band 0.7–0.8).

**Not exported:** an 8-mouse refit. It is not frozen and the Mice 7–8 test does not apply to a model fit on them (`bml.run` has no pooled mode yet, `notes/current.md` Open 0).

---

## 4. What is not in the dropdown, and why

v1 listed `BubbleBeat-Online` and `BubbleGPS-Online`. They are out of Phase 1:

- They are post hoc and under the project's own bar: Δelpd +3.9 ± 2.8 and +6.0 ± 3.1, both below 2 SE ([`final_model/README.md`](../../final_model/README.md)).
- Their key feature (`dz7`/`dz8`) tracks the controller's interlock flag: controlling for the flag drops `dz7`'s partial r to +0.24 (p 0.11) (`notes/current.md`, [`manuscript.tex`](../manuscript/manuscript.tex)).
- The online-feasible (uncentered) versions are **worse** than dose alone on total leave-one-mouse-out RMSE: 1.19 and 1.26 vs 1.18 (`notes/current.md`).
- The "Online" models do not exist. A running correlation from burst 10 is a different statistic from the full-target `dz7` the coefficients were fit on; they would have to be refit with the causal feature and frozen before any test.
- "Interlock" is not one thing. The project's flag is per recording, `goal_was_reduced`: the older controller stepped its goal down ([`scripts/sonication_eda.py:275`](../../scripts/sonication_eda.py)). `NewScopeTool`'s decider instead cuts voltage on a wideband, ultraharmonic or subharmonic crossing and counts it in `NUMWB` (`ScopeTool_Decider.m:133–142, 175–177`).
- A live display that adds +0.72 logit for "interlock" invites aiming for it. The manuscript says not to.

Testing them prospectively does not need the pop-up. Freeze their predictions from the saved recordings before any tissue arrives, as for Mice 7–8 ([`plan_external.md`](../../burst_ml/plan_external.md)); Mice 9–12 are the candidates.

---

## 5. Window layout

Illustrative values: rows of the frozen M3a prediction table for Mouse 7 (`predictions.csv`), not a recorded session. The odds line uses β₁'s 90% interval.

```text
+----------------------------------------------------------------------+
|  Delivery readout  [Live / Replay]        dose-only · AAV9 · 837 kHz  |
+----------------------------------------------------------------------+
|  Model: [ M3a: log-dose + mouse offset (pre-registered)       v ]     |
|  Settings check: OK   (f0 837 kHz · df 19.07 Hz · 5 baseline bursts)  |
|  Safety events this target: 0   (wideband / ultra / sub crossings)     |
+----------------------------------------------------------------------+
|  CURRENT TARGET   SSN 2 · burst 64 / 120                              |
|     Dose so far:      1.19                                            |
|     If stopped now:   25% GFP+   (50%: 13-41%   90%: 2.6-67%)         |
|     vs reference SSN 1 (dose 0.73):  odds x1.7  (90%: 1.4-2.1)         |
|  [ trajectory: running dose and the predicted median vs burst # ]     |
+----------------------------------------------------------------------+
|  THIS SESSION                                                         |
|   SSN | Bursts | Dose | Events | If stopped now (90% band)            |
|   T1  |  120   | 0.73 |   0    | 15%  (0.6-54%)                       |
|  >T2  |   64   | 1.19 |   0    | 25%  (2.6-67%)                       |
|   T3  |    0   |  --  |   --   |  --                                  |
+----------------------------------------------------------------------+
|  [ Reset ]   [ Export CSV ]   [ Model info / limits ]                 |
+----------------------------------------------------------------------+
```

Display rules:

- **Range guard.** Below 0.34 or above 3.33 the readout shows "outside the range the models were fit on" and no number. Early in a sonication nothing shows until the running dose enters the range.
- **"If stopped now" is mandatory wording.** The models were fit on end-of-target dose; partial-sonication predictions are untested.
- **The band does not narrow during a session.** A mouse's level is unknown (7–36% at dose 1) and no acoustic variable predicts it (level vs the reference target's voltage r −0.03, vs its dose r +0.20, n = 8; `notes/current.md`). Do not draw a band that shrinks as bursts accumulate.
- **Events are shown as a count and a label, never as an input.** `Export CSV` writes timestamp, SSN, bursts, dose, model, q05–q95, `in_range`, and the `delivery_models.json` hash. A formal prospective prediction is still generated from the recordings by script and committed before tissue is analysed.

---

## 6. Hazards of running inside the burst loop

| Hazard | Why it matters here | Mitigation | Check |
|---|---|---|---|
| **Latency** | `BusyMode 'drop'` (§1): an overrunning callback loses the next burst. MATLAB runs timer callbacks on one thread, so moving drawing into a second timer only moves the delay | per-update work is a 41-bin sum, a running total and one `interp1`. Graphics only through `set` on existing line, patch and text objects (no rebuilds); redraw throttled; no `drawnow` in the tool (line 636 already flushes) | Stage 3: max and 99.9th-percentile hook time ≤ 5% of `Cycle` over a 6-target run with the window open, and no extra dropped ticks vs a run without the hook |
| **Writes to shared state** | the tool runs next to `global parameters`, `niscope`, `AWG`, `graphics` | read what it needs into its own state; no assignment to any global; reviewed by the lab | Stage 2: `isequal` of the globals before and after every `Update` over a full replay |
| **Current figure and focus** | `figure(h)` or a bare `plot` changes `gcf`/`gca` | create the window once; update through explicit handles only. The live-plot code read here already uses explicit handles (`addpoints(graphics.*)`, `set(graphics.*)`, lines 644–675); grep the rest of the code base for `gcf`, `gca` and bare `plot(` before relying on it | Stage 2/3: open, close and reopen mid-run; live plots unchanged |
| **Blocking calls** | `errordlg`, `questdlg`, `uiwait`, `input`, `keyboard` would stall the timer thread | forbidden in the tool; errors go to a status line | code search; fault test |
| **Bad input or bad model file** | NaN bursts, `NMPREs` missing, corrupt or old `delivery_models.json` | the tool validates the file at load (version, hash, ranges) and on any error disables itself with a message; the hook's `try/catch` is the second layer | Stage 3: corrupt the file mid-run; the sonication is unaffected |
| **Ownership of the lab's code** | the hook is an edit to the controller | deliver it as a one-line patch for the controller's owner to review and apply; we do not edit the lab's copy | sign-off recorded here |

---

## 7. Test ladder (details in the companion spec)

| Stage | Where | Needs | Shows |
|---|---|---|---|
| **0 — dose definition** | this Mac | nothing new | the online recipe reproduces `cum_2nd_harmonic_xlsx` on all recordings; how `NMCavH2` relates to dose; how much a session-level baseline, window width and gain change the dose |
| **1 — replay GUI** | this Mac | `.venv` (PyQt6, matplotlib, scipy are installed) | the UI and the table-based predictions on real recordings from `data/acoustic/US_Data.zip`, with fault injection |
| **2 — production MATLAB code** | any MATLAB (not installed on this Mac) | MATLAB | the `.m` code matches Python; the globals are untouched; close and reopen recover the history |
| **3 — `NewScopeTool` simulate mode** | lab Windows PC | the lab | wiring, timing, crash safety. `Devices/niscope simulate/MyniScopeReadFFT.m` returns `rand(1, ffN)`, so numbers are meaningless. With ratios near 1 the dose stays near n/10⁴ ≈ 0.012 and the range guard must fire |

Simulate mode in `NewScopeToolStart.m` is chosen by `getenv('COMPUTERNAME')`; it is the case for `PHS011269` (Nathan's machine). The lab PC would need its own case (the lab's file) or the run happens on that machine.

---

## 8. Out of scope: closed-loop use

Nothing here may change voltage, goals or stopping. The project's own conclusion is that the model is not a controller that hits a delivery target in a new mouse (`notes/current.md`), and the manuscript says the same. `ScopeToolController` does call a decider by name (`feval(parameters.CONTROLLERNAME, ...)`, line 577), so a custom one is mechanically easy; that is exactly why it needs its own spec, prospective validation on new animals, and the lab's sign-off before anyone writes it.

---

## 9. Assumptions and open questions

| # | Assumption or question | Rests on | How it gets checked |
|---|---|---|---|
| A1 | Mice 1–24 were recorded with the **older ScopeTool**, not the `NewScopeTool` beta | the files carry `data.posx.HarmGoal`, `DummyBursts` etc., the format `ConvertOldScopeToolFiles.m` converts | ask the lab |
| A2 | The live acquisition (carrier, df, window, FFT scaling, receiver) matches the recordings' | not checked | Stage 0 compares `data.niscope` fields with a live session's; ask the lab |
| A3 | One session-level baseline (first target) gives nearly the same dose as per-target baselines | not checked | Stage 0, T0.4; proposed rule: accept if the median shift in log-dose is under 0.05 (about 1 point of GFP+ near 30%) and the maximum under 0.15 |
| A4 | "If stopped now" is a fair use of a model fit on end-of-target dose | not tested; no tissue exists at partial doses | label it untested |
| A5 | Doses outside 0.34–3.33 are out of range | training range | range guard |
| A6 | The band cannot narrow within a session | no acoustic predictor of mouse level (n = 8) | revisit with more mice |
| A7 | `NUMWB` (wideband, ultraharmonic or subharmonic crossings) is not the project's `interlock` | `ScopeTool_Decider.m:133–142, 175–177`; `sonication_eda.py:275` | show the count only |
| A8 | The models are for AAV9 | histology is Mice 1–8, all AAV9 | label |

---

## 10. Deliverables and order of work

1. **Stage 0:** `scripts/dose_parity_check.py` and `tests/test_online_dose.py`; writes `results/online_dose/`.
2. `scripts/export_delivery_models.py` → `delivery_models.json`, with a test that the table reproduces `predictions.csv` for M3a and M2 within the stated Monte-Carlo tolerance.
3. `scripts/sim_delivery_popup.py` (Stage 1).
4. `matlab/dose_update.m`, `matlab/predict_delivery_core.m`, `matlab/DeliveryPredictorTool.m`, `matlab/sim_replay_newscopetool.m`, `matlab/verify_parity.m` (Stage 2).
5. The hook as `matlab/hook.patch`, for the lab to review (Stage 3).

Items 1–3 need only this Mac. Items 4–5 need MATLAB and the lab's agreement. [`ARCH.md`](../../ARCH.md) lists model deployment as dependent on need and accuracy. None of the manuscript's open items (the pipeline B hand count, review ✓ on 25 of 43 sections, template-only pipeline B, the Mice 7–8 exclusion reasons) depends on this work, and none of this work replaces them.

---

## 11. What changed from v1

- **Dose.** v1 said the models were trained on "legacy `log10` AUC", gave `D = Σ max(h2_log10, 0)·Δt`, and proposed dB ÷ 20. The definition is §2's; `NMCavH2` cannot stand in.
- **Band.** v1 said `NewScopeTool` sums H2 + H3. That depends on `FreqRatios` (the template makes H3 the same band as H2), and the widths differ (±2000 Hz or ±900 Hz vs ±381 Hz).
- **Intervals.** v1's formula left out the beta-binomial dispersion φ, so its bands (mock-up: 90% 13–63% at dose 1.42) were narrower than M3a's frozen ones (90% 3.5–71% at dose 1.38). v2 ships the predictive quantiles themselves.
- **Parity test.** "Match the frozen predictions to 1e-4" cannot pass against Monte-Carlo quantiles; it is replaced (companion §8).
- **Badges.** "VALIDATED" became what was tested (§0, §3), and the exploratory models left the dropdown (§4).
- **Risk.** "Zero risk" became a hazard table (§6); the `BusyMode 'drop'` timer was the missing item.
- **Removed.** The "`NMmaxHsum` bug" (v1 §3.4). At line 596 `status = 4` ends that target's timer, and each target's loop sets `status = 1` again (line 361); it reads as intended. Read only, not run.
- **Corrected paths and facts.** The ground-truth file is `cumulative_dose_delivery.csv`, not `pooled_targets.csv`; simulate mode is keyed to a computer name; the lab's own `ConvertOldScopeToolFiles.m` is the reference for turning old recordings into `parameters`-style structs; Stage 0 is new.
