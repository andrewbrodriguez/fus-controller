# NewScopeTool Integration Spec — Live Dose & Delivery Readout (read-only by default)

> **Status:** v4, 2026-12-09. **Implemented and checked on replayed sessions of Mice 1–8, and on the lab's own `ScopeTool_Decider.m` with made-up spectra; not yet run inside `NewScopeTool` itself, not reviewed by the lab.** Stages 0–2 are done on this Mac (Python, and MATLAB R2026b); Stage 3 (the lab PC) and the lab's sign-off are open, and a person has not yet looked at the Stage 1 window (agents here cannot see figures). §10 says what exists and where, §11 what changed from v3, v2 and v1.
> **Companion:** [local-simulation-spec.md](local-simulation-spec.md) (replay, tests, acceptance checklist).
> **Scope, Phase 1:** two ways in, reading the same numbers. (a) A **read-only** pop-up, `DeliveryPredictorTool.m`, beside `NewScopeTool` (one hook line in the controller). (b) The same dose and prediction inside the controller's decider function, `ScopeTool_Decider_Dose.m`, chosen by name through `parameters.CONTROLLERNAME`; the lab asked for this form (§1, §8). The running 2nd-harmonic **dose** and what the dose-only models say about GFP+ delivery are shown and stored; the voltage stays the lab decider's. The one exception is an opt-in dose stop in (b), off unless set, never run on a live system (§8).
> **Not in scope:** using the prediction to set a voltage or a goal, and the exploratory `BubbleBeat` / `BubbleGPS` models (§4).

---

## 0. What the readout can and cannot say

| Statement | Support | Source |
|---|---|---|
| Higher dose goes with more delivery within a mouse | Within-mouse r +0.62 to +0.95, positive in all eight mice; Spearman ρ +0.49 and +0.83 on the two new mice (P3) | [`notes/current.md`](../../notes/current.md), [`verdicts.csv`](../../burst_ml/results/external_m7_m8/verdicts.csv) |
| Log-dose beats no-dose in a new mouse | elpd +1.24 and +3.38 over the no-dose model (Mice 7, 8) | `plan_external.md` (P1) |
| Absolute GFP+% in a new mouse | RMSE 10.8 points on Mice 7–8 (no-dose model 20.3; both mice's levels were inside the Mice 1–6 range). The expected error for an arbitrary new mouse is 17.0 points, R² 0.37. Median 90% band width: 62 points (M3a), 55 (M2), 69 (no dose) | [`scored_targets.csv`](../../burst_ml/results/external_m7_m8/scored_targets.csv) (RMSE computed 2026-12-09), [`verdicts.csv`](../../burst_ml/results/external_m7_m8/verdicts.csv) (S4: both mice's levels inside the Mice 1–6 range), [`final_model/README.md`](../../final_model/README.md) |
| **Not tested** | mid-sonication ("if stopped now"); AAV.CPP16 (Mice 13–24 per the README; no tissue yet); carriers other than 837 kHz; controllers other than the one that made the recordings; doses outside 0.34–3.33 | §9 |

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

**The hook** is one new line between 636 and 637, after the existing `drawnow limitrate` ([`matlab/hook.patch`](../../matlab/hook.patch); `scripts/install_newscopetool_readout.py` applies it to a copy, keeps the file's CRLF endings, and reverts it byte for byte):

```matlab
try DeliveryPredictorTool('Update'); catch; end
```

This spelling adds no message to MATLAB's Code Analyzer for the controller (260 before and after, R2026b; the first spelling tried, `try; … catch; end`, added one, an unnecessary semicolon).

The tool recomputes from `parameters.NMs` whenever it is called, so a skipped call (for example `graphics.NOADD = 1`) loses nothing, and its window can be opened and closed at any time. **The engine must be called from the first target on**: see "Controller layout" in §2.

**What the hook does not guarantee.** The sonicator is a MATLAB timer, `fixedRate`, `Period = parameters.Cycle` (1 s by default, `ControlTool.m:33`; halved if `interleave_low > 0`), with `BusyMode 'drop'` (`ScopeToolController.m:376–379`). `try/catch` stops an error from reaching the controller. It does nothing about **time**: a callback that overruns its period makes the next tick get dropped, silently. "Read-only" is therefore a design rule to be tested (§6), not a property we can assume.

**The decider.** `feval(parameters.CONTROLLERNAME, bigindex, index)` (line 577) calls whatever function that field names, with the burst already stored. The function returns the next voltage; the controller then clamps it (581–587), applies `NMmaxHsum` and `NMmaxNgood` (589–607, each sets the voltage to 0 and `status = 4`) and keeps it as the target's next voltage (621; skipped on the low-voltage bursts of an interleaved session, which the settings guard refuses anyway). `ScopeToolController('Initialize')` sets the field to `'ScopeTool_Decider'` unconditionally (line 29), and the SONICATE button initialises again when the number of targets has changed, after a dialog that says the data will be cleared and asks to continue (lines 236–241). So a custom decider has to be selected **after** the Controller Script's `ScopeToolController` line, and again after such a re-initialisation; the pop-up shows which decider is active (§5). [`matlab/ScopeTool_Decider_Dose.m`](../../matlab/ScopeTool_Decider_Dose.m) is that function (§8). The lab describes `NewScopeTool` as an updated version of older software that is still in beta: expect bugs, and treat everything above that was read rather than run (§9 A9, A13–A15) as unconfirmed.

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
dose_k = (5 + sum(A(1:k)) / B) / 1e4;                 % A(1:k): this target's bursts; 5 = the training files' baseline count (a constant, 0.0005)
```

**Controller layout** (read from `ScopeToolController.m`, not run). `parameters.NMs` is not one growing array. At each target's start `bigindex = (curij − 1)·NBurstsForSonication`, a target's bursts fill its own block, and the columns not yet used hold zeros, with `Burst_Number` and `Sub_Sonication_Index` NaN there (lines 557–564, 786–787). `init_current_sonication_data` zeroes `NMPREs` before every target (line 881) and `getDummys` refills it for the first target only (line 342). So the live dose can only use the **session baseline**: the first target's zero-volt bursts. The engine (`matlab/dose_update.m`, `src/fus/online.py`) therefore groups bursts by `Sub_Sonication_Index`, not by position; keeps its own copy of `B`; shows *no dose*, and says so, when it never saw a usable `NMPREs` (hook added after the first target, or `Reset` mid-session); rebuilds from the arrays when the burst index goes backwards (a target re-run); and replaces `B` when a different usable `NMPREs` appears (a new run). The training definition used each target's *own* five bursts: §9 A3 gives the size of the difference.
### Why `NMCavH2` cannot stand in for dose

| | Project dose | `NewScopeTool` `NMCavH2` (`ScopeTool_Decider.m:51–62`) |
|---|---|---|
| Per-burst quantity | band-summed **linear** magnitude ÷ baseline | `20·(mean over band bins of log10(S) − log10(fdivider)) − Hcorrection`, with `S` the magnitude spectrum: **dB** of a mean of logs |
| Band | 2·f₀ ± 381 Hz | `unique([NMbandH2 NMbandH3])` at `FreqRatios(1:2)·f₀`, half-width `W1` (2000 Hz in `ScriptTemplate.m`, 900 Hz in `ControlTool.m`). `ScriptTemplate.m` sets `FreqRatios = [2 2 2.5 1.5]`, so "H3" is the same band as H2 unless a session changes it |
| Baseline | the target's own first 5 zero-volt bursts | one set per session (`getDummys` runs for the first target only, line 342); 5 bursts in `ControlTool.m:51`, 10 in `ScriptTemplate.m:31`; `fdivider` and `Hcorrection` (lines 740–747) |
| Accumulation | cumulative sum, ÷ 10⁴ | per burst. While control is on it sits near the goal (`NMHgoal`, `[10 12]` in the template): it is the **regulated variable** |

The older ScopeTool kept its per-burst harmonic number (`HH`) and goal in `log10` units; the lab's `ConvertOldScopeToolFiles.m` multiplies both by 20 to get `NewScopeTool`'s dB (lines 249–257). So ÷ 20 does link the two controllers' regulated numbers. It does not give dose: a mean of logs over a band is not the log of the band's sum, dB and a linear ratio are related by an exponential, and the baselines differ. The tool must recompute dose from `NMs`, as above, and ignore `NMCavH2`.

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
- **Table:** q05, q25, q50, q75, q95 of the predicted GFP+ fraction on a 200-point log-dose grid whose endpoints are the training range (0.342, 3.332). Same predictive as `bml.loao.predict` (a new animal's offset for M3a, a beta-binomial draw at `n_nominal` = 15,085), with 1,000 posterior draws × 4,000 replicates per grid point and a fixed seed. The Monte-Carlo standard error is at most 0.045 points (M3a) and 0.048 (M2). A second seed (777) moves no table entry by more than 0.113 (M3a) and 0.086 (M2) points, against a criterion of 0.2; both are recorded in the file (`seed_check`). With 1,000 replicates the second-seed difference was 0.22 points for M3a, which missed the criterion, hence 4,000. Against the frozen `predictions.csv` for the 12 test targets the M3a table differs by at most 0.25 points (rms 0.07); M2 by at most 5.1 (rms 1.1). The frozen M2 quantiles rest on only 1,000 draws (M2 has no animal effect, so `predict` uses `n_a = 1`, [`loao.py:76`](../../burst_ml/bml/loao.py)): the table is the more accurate of the two, and the companion's M2 tolerance reflects that.
- **Slope quantiles** of `beta1` (M3a: 0.650 / 1.095 / 1.516 at q05 / q50 / q95, [`posterior_summary.csv`](../../burst_ml/results/posterior_summary.csv)) for the relative readout below.
- **Metadata:** version, date, git head, draws hash, the dose definition above as text, `f0_hz`, `df_hz`, `n_baseline`, `half_window_bins`, `scale`, dose range.
- JSON is read with `jsondecode` (R2016b or later); write a `.mat` copy only if the lab PC predates that.

No sampling happens in MATLAB, so there is no random state and the bands cannot jitter. Parity between Python and MATLAB reduces to the same linear interpolation in log dose (§7). MATLAB writes it as arithmetic instead of calling `interp1`, which ran on every burst and stalled one now and then for 10–30 ms; the two agree to 1e-16.

**Relative readout (off by default until the lab agrees).** Under M3a the mouse offset is shared by a mouse's targets, so the odds of a target relative to a chosen reference target are (D / D_ref)^β₁ with the offset cancelled, using only β₁'s quantiles. Mouse 6's slope was about 0.2× the others' (`notes/current.md`), so this assumes a shared slope. The reference is chosen by the operator once it has finished; in replay it is detected as in [`scripts/reference_target.py`](../../scripts/reference_target.py) (120 programmed bursts, goal band 0.7–0.8).

**Not exported:** an 8-mouse refit. It is not frozen and the Mice 7–8 test does not apply to a model fit on them (`bml.run` has no pooled mode yet, `notes/current.md` Open 0).

---

## 4. What is not in the dropdown, and why

v1 listed `BubbleBeat-Online` and `BubbleGPS-Online`. They are out of Phase 1:

- They are post hoc and under the project's own bar: Δelpd +3.9 ± 2.8 and +6.0 ± 3.1, both below 2 SE ([`final_model/README.md`](../../final_model/README.md)).
- Their key feature (`dz7`) cannot be told apart from the interlock flag at N = 47 (r = +0.60 between them): controlling for the flag drops `dz7`'s partial r to +0.24 (p 0.11) ([`manuscript.tex`](../manuscript/manuscript.tex), `notes/current.md`).
- The online-feasible (uncentered) versions are **worse** than dose alone on total leave-one-mouse-out RMSE (log-odds): 1.19 and 1.26 vs 1.18 (`notes/current.md`).
- The "Online" models do not exist. A running correlation from burst 10 is a different statistic from the full-target `dz7` the coefficients were fit on; they would have to be refit with the causal feature and frozen before any test.
- "Interlock" is not one thing. The project's flag is per recording, `goal_was_reduced`: the older controller stepped its goal down ([`scripts/sonication_eda.py:275`](../../scripts/sonication_eda.py)). `NewScopeTool`'s decider instead cuts voltage on a wideband, ultraharmonic or subharmonic crossing and counts it in `NUMWB` (`ScopeTool_Decider.m:133–142, 175–177`).
- Interlocked targets (9 of 47) came in +0.72 log-odds above the shared dose curve, against −0.17 for the rest. The manuscript's advice is to log interlocks, not to aim for them, and without safety histology it cannot say whether that extra signal is safe opening or damage. A live display that rewards them would invite aiming for them.

Testing them prospectively does not need the pop-up. Freeze their predictions from the saved recordings before any tissue arrives, as for Mice 7–8 ([`plan_external.md`](../../burst_ml/plan_external.md)); Mice 9–12 (AAV9, same session, recordings in the zip) are the candidates if the lab images them (`notes/current.md`).

---

## 5. Window layout

The text lines below are real output of the Stage 2 MATLAB tool (`DeliveryPredictorTool`'s text, captured 2026-12-09): Mouse 7's saved session replayed in firing order with the controller's block layout (§2), stopped at burst 64 of its second target, target 1 as the reference, models file `2d30f157a5d9`. The bracketed lines (model selector, the two axes, the buttons) are a hand-drawn sketch of where those controls sit. Positions, fonts and colours are as coded and **have not been looked at by a person**.

```text
Delivery readout   [Replay]   dose-only | AAV9 | 837 kHz            badge: DOSE-ONLY - TESTED ON 2 MICE
Model: [ M3a: log-dose + unknown mouse offset (pre-registered primary)   v ]
Settings check: OK   (f0 837 kHz | df 19.07 Hz | 5 baseline bursts)
Safety events this target: 0   (wideband / ultra / sub crossings)
CURRENT TARGET   SSN 2 | burst 64 / 247
   Dose so far:      0.45
   If stopped now:   8.4% GFP+  (50%: 2.4-19%, 90%: 0.1-43%)
   vs reference SSN 1 (dose 1.19):  odds x0.34  (90%: 0.23-0.53)
Controller: ScopeTool_Decider_Dose   |   dose stop off
   [ two axes: running dose vs burst, with the models' range shaded;
     predicted median and 50% / 90% bands vs burst ]
   SSN  Bursts    Dose  Events   If stopped now (90% band)
   S1      127    1.19       0   25%  (2.6-67%)
 > S2       64    0.45       0   8.4%  (0.1-43%)
   S3        0      --      --   --
   S4        0      --      --   --
   S5        0      --      --   --
   S6        0      --      --   --
[ Reset ]   [ Export CSV ]   [ Model info / limits ]
191 bursts processed   |   dose-only, tested on 2 mice (AAV9, 837 kHz)   |   models file 2d30f157a5d9
```

The "burst 64 / 247" denominator is `NBurstsForSonication`, the length of a block, which the replay sets to its longest target. The table's S1 row is the same first target's final dose, 1.19, whose frozen M3a band for Mouse 7 is 90% 2.6–67%.

Display rules:

- **Range guard.** Below 0.34 or above 3.33 the readout shows "outside the range the models were fit on" and no number. Early in a sonication nothing shows until the running dose enters the range.
- **"If stopped now" is mandatory wording.** The models were fit on end-of-target dose; partial-sonication predictions are untested.
- **The band does not narrow during a session.** A mouse's level is unknown (7–36% at dose 1) and no acoustic variable predicts it (level vs the reference target's voltage r −0.03, vs its dose r +0.20, n = 8; `notes/current.md`). Do not draw a band that shrinks as bursts accumulate.
- **The controller row says which decider is selected and whether the dose stop is armed** (§8). "dose stop ARMED at X" is in the warning colour; a limit that is set while another decider is selected reads "set but NOT ACTIVE" in red, because the controller silently sets the plain decider back when it re-initialises (§1).
- **Events are shown as a count and a label, never as an input.** `Export CSV` writes timestamp, SSN, bursts, dose, model, q05–q95, `in_range`, and the `delivery_models.json` hash. A formal prospective prediction is still generated from the recordings by script and committed before tissue is analysed.

---

## 6. Hazards of running inside the burst loop

| Hazard | Why it matters here | Mitigation | Check |
|---|---|---|---|
| **Latency** | `BusyMode 'drop'` (§1): an overrunning callback loses the next burst. MATLAB runs timer callbacks on one thread, so moving drawing into a second timer only moves the delay | per-update work is a 41-bin sum and a running total, plus, when a prediction is wanted, a linear interpolation written as arithmetic (§3). Graphics only through `set` on existing line, patch and text objects (no rebuilds); redraw throttled; no `drawnow` in the tool (line 636 already flushes) | Stage 2, this Mac, hidden window, Mice 7–8: hook median 14 µs, max 1.3 ms = 0.13% of `Cycle`; decider with our layer median 48 µs, max 1.3 ms (both vary a little between runs; [`matlab_checks.json`](../../results/online_dose/matlab_checks.json) has the last). **Stage 3:** max and 99.9th-percentile time ≤ 5% of `Cycle` over a 6-target run with the window open, and no extra dropped ticks vs a run without the hook |
| **Writes to shared state** | the tool runs next to `global parameters`, `niscope`, `AWG`, `graphics` | read what it needs into its own state; no assignment to any global; reviewed by the lab | Stage 2: `isequal` of the globals before and after every `Update` over a full replay |
| **Current figure and focus** | `figure(h)` or a bare `plot` changes `gcf`/`gca` | create the window once; update through explicit handles only. The live-plot code read here already uses explicit handles (`addpoints(graphics.*)`, `set(graphics.*)`, lines 644–675); grep the rest of the code base for `gcf`, `gca` and bare `plot(` before relying on it | Stage 2/3: open, close and reopen mid-run; live plots unchanged |
| **Blocking calls** | `errordlg`, `questdlg`, `uiwait`, `input`, `keyboard` would stall the timer thread | forbidden in the tool; errors go to a status line | code search; fault test |
| **Bad input or bad model file** | NaN bursts, `NMPREs` missing, corrupt or old `delivery_models.json` | the tool validates the file at load (version, hash, ranges) and on any error disables itself with a message; the hook's `try/catch` is the second layer | Stage 3: corrupt the file mid-run; the sonication is unaffected |
| **Ownership of the lab's code** | the hook is an edit to the controller | deliver it as a one-line patch for the controller's owner to review and apply; we do not edit the lab's copy. The decider needs no edit at all: it is a new file selected by name | sign-off recorded here |
| **The decider writes into `parameters`** | `ScopeTool_Decider_Dose` assigns its own `NMDose*` fields and, only when the opt-in stop fires, `status` and a returned voltage of 0 | a source test limits the assigned fields to those and the voltage to 0 in the stop branch; the lab decider runs first and its voltage is what is returned; an error in our part is caught, switches it off with one warning and leaves the lab's voltage | Stage 2: same voltage as the base decider on every burst of Mice 7 and 8 and on the lab's own decider (made-up spectra), every other `parameters` field identical (§8). Stage 3 open |
| **First call** | loading the models file, and MATLAB's first-call costs, would land inside burst 1: 22 ms (2% of a 1 s `Cycle`) here with MATLAB's Java already running, and about 0.6 s (60%) in a fresh MATLAB process, where the SHA-256 starts Java (measured once during development, not recorded in a checks file) | a warm-up call, `ScopeTool_Decider_Dose` with no arguments, from the Controller Script before SONICATE; without it the first burst does the work and prints that it did | Stage 2: first burst 22 ms without the warm-up, ordinary bursts with it (`decider_cold_first_burst_ms` in [`matlab_checks.json`](../../results/online_dose/matlab_checks.json)). Stage 3, on a cold MATLAB: open |

---

## 7. Test ladder (details in the companion spec)

| Stage | Where | Needs | Shows | Status (2026-12-09) |
|---|---|---|---|---|
| **0 — dose definition** | this Mac | nothing new | the online recipe reproduces `cum_2nd_harmonic_xlsx` on all recordings; how `NMCavH2` relates to dose; how much a session-level baseline, window width and gain change the dose | **done**: [`results/online_dose/`](../../results/online_dose/README.md). Parity 1.6e-15; rule A3 **not met** (§9) |
| **1 — replay GUI** | this Mac | `.venv` (PyQt6, matplotlib, scipy are installed) | the UI and the table-based predictions on real recordings from `data/acoustic/US_Data.zip`, with fault injection | **built and tested** (`scripts/sim_delivery_popup.py`, `tests/test_readout.py`, offscreen). **A person has not yet looked at the window** |
| **2 — production MATLAB code** | MATLAB; R2026b (base product) is installed on this Mac | MATLAB | the `.m` code matches Python; the globals are untouched; close and reopen recover the history | **done**: `matlab/run_checks.m`, 33 of 33 checks ([`matlab_checks.json`](../../results/online_dose/matlab_checks.json)): parity with Python, the globals untouched, close and reopen, the decider against a stand-in for the lab's, and the lab's own `ScopeTool_Decider.m` on made-up spectra |
| **3 — `NewScopeTool` simulate mode** | lab Windows PC | the lab | wiring, timing, crash safety. `Devices/niscope simulate/MyniScopeReadFFT.m` returns `rand(1, ffN)`, so numbers are meaningless. With ratios near 1 the dose stays near n/10⁴ ≈ 0.012 and the range guard must fire | **open**: needs the lab |

Simulate mode in `NewScopeToolStart.m` is chosen by `getenv('COMPUTERNAME')`; it is the case for `PHS011269` (Nathan's machine). The lab PC would need its own case (the lab's file) or the run happens on that machine.

---

## 8. In the decider: the same numbers, and an opt-in stop

The lab asked for the dose and the prediction to live in the decider function, not only beside it. The controller allows that (§1): any function with the decider's signature, named in `parameters.CONTROLLERNAME`, is called every burst. [`matlab/ScopeTool_Decider_Dose.m`](../../matlab/ScopeTool_Decider_Dose.m) is one, and the lab's `ScopeTool_Decider.m` stays untouched: ours calls it first (the name is configurable, `parameters.NMDoseBaseDecider`), keeps its voltage, then adds the dose layer.

| | |
|---|---|
| **What it adds** | per burst, in `parameters` (so the saved data carry them): `NMDose`, `NMDeliveryQ` (the five quantiles), `NMDoseState` (no dose / ok / below or above the models' range / settings not validated), and per target `NMDoseStopBurst`; `NMDoseInfo` names the models file (SHA-256), model and limit. A console line every 10th burst (`NMDosePrintEvery`). A target's columns are cleared at its first burst, so a re-run leaves no old values |
| **What it never does** | change the lab decider's voltage (except the stop), write any other `parameters` field, or touch graphics, files or the GUI |
| **Selecting it** | after the Controller Script's `ScopeToolController` line: `parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';`, then one call of `ScopeTool_Decider_Dose` (warm-up, §6). Back to the plain decider by setting the name back, also mid-session. [`matlab/README.md`](../../matlab/README.md) has the lines |
| **Same numbers as the pop-up** | both run `dose_update.m` and `predict_delivery_core.m`; with both active they agree at every burst (checked, Mouse 7) |
| **When it breaks** | any error in our part gives one warning and switches it off for the session (`clear ScopeTool_Decider_Dose` re-arms it); the voltage stays the lab decider's. An error inside the lab's decider is not caught, as before |

**The dose stop, `parameters.NMmaxDose` (default `inf`: off).** Modelled on the controller's own `NMmaxHsum` and `NMmaxNgood` (lines 589–607). After the burst whose dose reaches the limit, our decider returns 0 V and sets `status = 4`; the controller's next tick finds the status not in `[0 1 2 3]` and stops the target's timer (lines 423, 639–642, read, not run). The rule is evaluated again on every burst, so if the controller did go on, the voltage would stay 0.

- **Armed** only by a positive finite number. Absent, `Inf` and `NaN` leave it off; anything else (zero, negative, text, a vector) leaves it off and says so, since a zero limit would end every target at once. At the first burst of each target the decider prints "Dose stop ARMED" with the limit.
- **Not applied** while the settings guard fails (carrier, bin width, baseline bursts, interleaving) or while there is no dose: it says so and the lab's controller carries on (fail-open). The same after an error in our part.
- **Overshoot.** The burst that reaches the limit is delivered, so the dose ends up to one burst's contribution above it (replay: limit 1.0, stopped at doses 1.00, 1.01, 1.01).
- **It is a stop on dose, not on delivery.** Dose tracks rank within a mouse; it does not give a mouse's overall level (§0, the 90% band is about 62 points wide). A dose limit equalises dose between targets and cannot promise a GFP+ fraction. The prediction is never an input to anything.
- **What has been shown.** On Mouse 7 replayed through the harness (a stand-in for the controller's calls and its status handling, with a stand-in for the lab's decider), a limit of 1.0 ended exactly the three targets whose dose reaches it, at bursts 103, 52 and 160, at the first burst at or above it, with voltage 0; the other three ran to the end with the stand-in decider's voltages. Bad limits, a failed guard and a fault inside our part leave the voltage alone. That is all: the stop has **never run on a live system, has no animal evidence behind any particular limit, and the lab has not reviewed it.**
- **Before anyone arms it:** the lab reviews the file; a Stage 3 run in simulate mode shows the controller really ends the target on `status = 4` from a decider other than its own rules and what its display does then; and someone decides what a dose limit means for the experiment (the project has no evidence for which one).

Out of scope, still: regulating delivery. The project's conclusion is that the model is not a controller that hits a delivery target in a new mouse (`notes/current.md`), and the manuscript says the same.

---

## 9. Assumptions and open questions

| # | Assumption or question | Rests on | How it gets checked |
|---|---|---|---|
| A1 | Mice 1–24 were recorded with the **older ScopeTool**, not the `NewScopeTool` beta | the files carry the older `posx` fields (`HarmGoal`, `curHarmGoal`, `DummyBursts`, `PcontrolKp`; [`extract.py:279–295`](../../src/fus/extract.py)) that `ConvertOldScopeToolFiles.m` reads, but keep spectra in `data.niscope.ff`, not `posx.data(i).rawdata.ff`: same lineage, layout unconfirmed | ask the lab |
| A2 | The live acquisition (carrier, df, window, FFT scaling, receiver) matches the recordings' | the recordings all have carrier 837 kHz, 19.0736 Hz bins, 131,072-bin spectra, `ffttype` 2, `fftaddwindow` 1, 5 MHz sampling and 5 zero-volt bursts ([`acquisition_settings.csv`](../../results/online_dose/acquisition_settings.csv)). **Nothing is known about a live session** | the tool's guard checks carrier, df, baseline count and interleaving, **not** FFT type, window or scaling: someone who can see a live session compares them (the lab) |
| A3 | One session-level baseline (first target) gives nearly the same dose as per-target baselines | **measured, rule not met.** Proposed rule: median shift in log dose < 0.05 and maximum < 0.15. Result over the 121 non-first targets of all 24 mice: median 0.065, 90th percentile 0.149, maximum 0.230 ([`baseline_source.csv`](../../results/online_dose/baseline_source.csv)). Through the M3a median that is 1.2 points of GFP+ (median), 5.7 at most; for the 41 non-first targets of the imaged Mice 1–8, 0.9 and 3.8. The 90% band is about 62 points wide | **Decision, proposed and pending the lab:** the live tool cannot use per-target baselines, so it shows the session-baseline dose and says so (info panel, exported limits text) instead of refusing. It would be refused only if the lab can record zero-volt bursts for each target, which would also remove the difference |
| A4 | "If stopped now" is a fair use of a model fit on end-of-target dose | not tested; no tissue exists at partial doses | label it untested |
| A5 | Doses outside 0.34–3.33 are out of range | training range | range guard |
| A6 | The band cannot narrow within a session | no acoustic predictor of mouse level (n = 8) | revisit with more mice |
| A7 | `NUMWB` (wideband, ultraharmonic or subharmonic crossings) is not the project's `interlock` | `ScopeTool_Decider.m:133–142, 175–177`; `sonication_eda.py:275` | show the count only |
| A8 | The models are for AAV9 | histology is Mice 1–8, all AAV9 | label |
| A9 | The controller lays `NMs` out in per-target blocks, and `NMPREs` holds only the first target's zero-volt bursts | read from `ScopeToolController.m` (lines 342, 557–564, 786–787, 881), **not run**. `matlab/sim_replay_newscopetool.m` builds `parameters` this way | Stage 3 |
| A10 | The hook is in place before the session's first target | an operating rule: with no usable `NMPREs` the tool shows no dose (§2) | `matlab/README.md`; nothing enforces it |
| A11 | The events count is the controller's own crossing counter, `NUMWBevents` | live: the tool prints the controller's counter. Replay: the stored per-burst `WB` series above `WBthresh` (0.1) reproduces the project's `wb_over` in all 145 recordings; recomputing the band from the saved spectra and thresholding it does not | information only (A7) |
| A12 | The replay harness reproduces what the controller hands the tool | it is built from reading the controller, not from running it; the recordings come from the older ScopeTool (A1). It also runs the lab's own decider function and band code on made-up spectra, which shows our wrapper works around that code, not that the physics or the real data path are right | Stage 3 |
| A13 | A custom decider chosen by name stays chosen | `ScopeToolController.m`: line 29 sets the default in `Initialize`, line 241 runs `Initialize` again at SONICATE when the number of targets changed, line 577 makes the call. A script that sets the name before `ScopeToolController` is overridden | the pop-up's controller row flags a limit set under another decider; ask the lab whether a script's choice should survive; Stage 3 |
| A14 | The lab's decider is what we read (`ScopeTool_Decider(bigindx, curindx)`, beta software), and the lab's PC has what it needs | read, and run here with harness-only stand-ins for `nanmean` and `nansum` (no Statistics Toolbox on this Mac; `matlab/harness_only/shims/`, never installed) | a source test pins our wrapper's call; `matlab/check_real_decider.m` reruns the lab's file when its folder is present: rerun on every new version of it |
| A15 | A decider that sets `status = 4` and returns 0 V ends the target as the controller's own rules do | read (lines 423, 589–607, 639–642), emulated by the harness, **not run** | Stage 3 |

---

## 10. Deliverables and order of work

1. **Stage 0 — done:** `scripts/dose_parity_check.py`, `src/fus/online.py`, `tests/test_online_dose.py`; writes `results/online_dose/`.
2. **Export — done:** `scripts/export_delivery_models.py` → `matlab/delivery_models.json`, with a test that the table reproduces `predictions.csv` for M3a and M2 within the stated tolerances.
3. **Stage 1 — built and tested; waits for a person to look at it:** `scripts/sim_delivery_popup.py`, `src/fus/replay.py`, `src/fus/readout.py`, `tests/test_readout.py`.
4. **Stage 2 — done:** `matlab/dose_update.m`, `predict_delivery_core.m`, `delivery_guard.m`, `delivery_text.m`, `load_delivery_models.m`, `DeliveryPredictorTool.m`, `sim_replay_newscopetool.m`, `verify_parity.m`, `run_checks.m` (all in [`matlab/`](../../matlab/README.md)); `scripts/export_replay_mat.py`; `tests/test_delivery_models_parity.py`, `tests/test_matlab_readout.py`.
5. **The decider — written and checked here, for the lab to review:** `matlab/ScopeTool_Decider_Dose.m` (§8), its harness stand-in `matlab/harness_only/StubLabDecider.m`, and `matlab/check_real_decider.m`, which runs the lab's own `ScopeTool_Decider.m` under it when the lab's folder is present. Selecting it is two lines in a Controller Script ([`matlab/README.md`](../../matlab/README.md)); the installer copies the files and selects nothing.
6. **The hook — written, for the lab to review:** `matlab/hook.patch`, and `scripts/install_newscopetool_readout.py` (`--check`, `--apply`, `--revert`; tested on scratch copies only, `tests/test_install_readout.py`). The local `NewScopeTool/` is untouched. Applying it, and Stage 3, need the lab.

Items 1–5 needed only this Mac. Item 6 and Stage 3 need the lab's agreement. [`ARCH.md`](../../ARCH.md) lists model deployment as dependent on need and accuracy. None of the manuscript's open items (the pipeline B hand count, the missing review ✓ on 25 of 43 kept sections, template-only pipeline B, the missing exclusion notes) depends on this work, and none of this work replaces them.

---

## 11. What changed

### From v3 to v4 (2026-12-09): the decider

- **Where the numbers live.** The lab asked for the dose and prediction inside the decider function. Added `ScopeTool_Decider_Dose.m`, selected by name through `parameters.CONTROLLERNAME` (§1, §8); the pop-up stays as the display. The old §8 ("out of scope: closed-loop use") is replaced: the prediction still drives nothing, but there is now an opt-in stop on **dose**, off by default and never run live.
- **Shared code.** The models loader, the settings guard and the readout's wording moved out of the pop-up into `load_delivery_models.m`, `delivery_guard.m` and `delivery_text.m`, so the pop-up and the decider cannot drift apart. The installer copies eight files instead of four.
- **Models file.** 4,000 replicates per grid point instead of 1,000, after a second seed moved M3a by 0.22 points against a 0.2 criterion (§3); the second-seed check is recorded in the file. The documented-example test no longer pins a rounded digit (25.49 vs 25.51 flipped between exports).
- **MATLAB.** `interp1` replaced by arithmetic in the per-burst lookup (§3); a warm-up call so the first burst is not slow (§6); the status line counts bursts processed instead of showing the controller's column index; the pop-up has a controller row (§5). 17 checks became 33, adding the decider, the stop, bad limits, faults and the lab's own decider on made-up spectra.
- **What did not change.** The dose definition, the models, the guard and the hook line. Stage 3 and the lab's sign-off are still open, and rule A3 is still not met (§9).

### From v1 to v2 (kept for the record)

- **Dose.** v1 said the models were trained on "legacy `log10` AUC", gave `D = Σ max(h2_log10, 0)·Δt`, and proposed dB ÷ 20. The ×20 is real for the controllers' regulated number (the lab's converter applies it), but our dose is not that quantity (§2); `NMCavH2` cannot stand in.
- **Band.** v1 said `NewScopeTool` sums H2 + H3. That depends on `FreqRatios` (the template makes H3 the same band as H2), and the widths differ (±2000 Hz or ±900 Hz vs ±381 Hz).
- **Intervals.** v1's formula left out the beta-binomial dispersion φ, so its bands (mock-up: 90% 13–63% at dose 1.42) were narrower than M3a's frozen ones (90% 3.5–71% at dose 1.38). Rebuilding the band without φ from the frozen draws gives about 12–58% at dose 1.38 (scratch check, 2026-12-09; the export tests will reproduce it). v2 ships the predictive quantiles themselves.
- **Parity test.** "Match the frozen predictions to 1e-4" cannot pass against Monte-Carlo quantiles; it is replaced (companion §8).
- **Badges.** "VALIDATED" became what was tested (§0, §3), and the exploratory models left the dropdown (§4).
- **Risk.** "Zero risk" became a hazard table (§6); the `BusyMode 'drop'` timer was the missing item.
- **Removed.** The "`NMmaxHsum` bug" (v1 §3.4). At line 596 `status = 4` ends that target's timer, and each target's loop sets `status = 1` again (line 361); it reads as intended. The one `break` on `status == 4` (line 399) is in the debug-mode burst loop, not the target loop. Read only, not run.
- **Corrected paths and facts.** The ground-truth file is `cumulative_dose_delivery.csv`, not `pooled_targets.csv`; simulate mode is keyed to a computer name; the lab's own `ConvertOldScopeToolFiles.m` is the reference for the old-to-new mapping (it reads a different file layout than ours, companion §6); Stage 0 is new.
