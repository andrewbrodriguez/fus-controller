# Local Simulation & Replay Spec — NewScopeTool Delivery Readout

> **Status:** v4, 2026-12-09. Stages 0–2 are built and were run on this Mac (§8 gives each result), including the decider `ScopeTool_Decider_Dose.m` and, on made-up spectra, the lab's own decider. Stage 3 and a person's look at the Stage 1 window are open. [integration-spec.md](integration-spec.md) §11 lists what changed from v1 to v3 and in v4.
> **Companion:** [integration-spec.md](integration-spec.md): dose definition (§2), models and export (§3), hazards (§6).
> **Goal:** check the delivery readout (the read-only pop-up, and the same numbers inside the controller's decider) **without ultrasound hardware**, in four steps: **Stage 0** the dose definition, on this Mac, no MATLAB; **Stage 1** a replay GUI on this Mac (Python); **Stage 2** the production MATLAB code against replayed sessions (MATLAB R2026b is installed on this Mac); **Stage 3** inside `NewScopeTool`'s simulate mode on the lab PC.

---

## 1. Why a dedicated simulator

`NewScopeTool` has a simulate mode (`Devices/niscope simulate/`), but it cannot test a delivery readout:

1. **Random noise, not bubbles.** `MyniScopeReadFFT.m` fills each spectrum with `rand(1, ffN)` (lines 56–57): no harmonic ramp, no plateau, no wideband events.
2. **Windows plumbing.** The folder ships `.mexw64` binaries, `NewScopeToolStart.m` hard-codes `H:\waveforms`, and simulate mode is chosen by `getenv('COMPUTERNAME')` (the `PHS011269` case, Nathan's machine).
3. **A different machine.** The lab PC is Windows. This Mac has `.venv/bin/python` (`PyQt6`, `matplotlib` 3.11, `scipy` 1.18, `fus.archive`) and MATLAB R2026b (base product; `matlab -batch` works), so Stages 0–2 run here and only Stage 3 needs the lab.

The simulator replays **the recordings the models were fit on**, read straight out of `data/acoustic/US_Data.zip` through `fus.archive` (the zip is the only copy: never unpack it, per `AGENTS.md`).

---

## 2. Replay stream and packet schema

Stage 0 and Stage 1 (Python) and Stage 2 (MATLAB) consume the same per-burst stream, built with [`fus.archive`](../../src/fus/archive.py) and [`fus.extract`](../../src/fus/extract.py).

| Column (`fus.replay.COLUMNS`) | Meaning |
|---|---|
| `mouse` | 1–24. Mice 1–8 also have histology; 9–24 are acoustic only |
| `big` | 1-based position in the replay struct's `NMs` (sonicating bursts of all targets, firing order). The MATLAB harness spreads targets into the controller's blocks |
| `ssn`, `position`, `recording` | session target number in firing order; `TargetN` = position N for Mice 2–24, Mouse 1 per [`data/README.md`](../../data/README.md); the recording's name |
| `burst` | 1-based index within the target's sonicating bursts |
| `is_baseline` | always False in the session stream: the zero-volt bursts are in `NMPREs`, first target only. `packets_by_target` (the training convention, each recording's own baseline) has the zero-volt rows |
| `t_sec`, `voltage` | `burst / prf_hz`; AWG1 drive voltage |
| `area_h2` | sum of the linear magnitudes over the 41-bin window (what `NMs(W, :)` holds live); NaN if the window is off the axis |
| `baseline_B`, `n_baseline_used` | the baseline the engine used and how many zero-volt bursts it came from |
| `h2_norm` | `area_h2 / baseline_B` |
| `dose_k` | the engine's causal running dose of the target, `(5 + cumsum(h2_norm)) / 1e4` |
| `n_skipped` | bursts of this target the engine could not use (NaN, ≤ 0, no baseline): shown in the status line |
| `wb_ctrl` | the controller's own stored per-burst wideband metric (`WB`) |
| `wb_norm` | the wideband area recomputed from the saved spectra and normalised (the project's analysis quantity). Information only |
| `wb_event` | `wb_ctrl > wb_thresh` (`WBthresh`, 0.1 in all 145 recordings). This reproduces the project's per-recording `wb_over` count in all 145 recordings ([`recordings.csv`](../../results/acoustic_eda/recordings.csv)); thresholding `wb_norm` reproduces none of them. A per-burst marker only: the older controller stepped its goal down after a few crossings and `NewScopeTool` counts crossings its own way (`NUMWB`), so this is a **proxy** for both |
| `wb_count` | running count of `wb_event` in the target: the "Safety events" the window shows |
| `goal_reduced` | recording-level: the older controller stepped its goal down (`Recording.goal_was_reduced`). No per-burst timing of that exists; shown only after the target ends |

Stage 0 also computes `nm_db`, `NewScopeTool`'s per-burst metric from the same spectrum (T0.3).

**Ground-truth sidecar (Mice 1–8), post-replay only, never fed to a model.** From [`results/histology/slices/cumulative_dose_delivery.csv`](../../results/histology/slices/cumulative_dose_delivery.csv): `gfp_fraction` (pipeline B, ΣGFP+ ÷ ΣNeuN) and `gfp_area_mm2` (pipeline A), with `dose` and `n_sonications`. Region follows the study design in the manuscript: T1/T4 anterior striatum, T2/T5 lateral striatum/cortex, T3/T6 thalamus; T1–T3 right.

---

## 3. The online engine (shared by Python and MATLAB)

1. **Settings check.** Requirements come from `delivery_models.json`: carrier within 1% of 837 kHz, df within 1% of 19.07 Hz, at least 3 baseline bursts. Failing any → "not validated for these settings", no prediction.
2. **Dose.** Exactly [integration-spec §2](integration-spec.md#2-dose-one-definition): window `W` = 41 bins around the bin nearest 2·f₀; `B` from the baseline bursts; `dose_k = (5 + Σ_{j≤k} A_j/B) / 1e4`.
3. **Guards.** A burst whose `A_j` is NaN or ≤ 0, or any burst while `B` is unavailable or ≤ 0, contributes nothing and is counted in `n_skipped`, shown in the status line. The engine never outputs NaN. Below 0.34 or above 3.33 → "outside range", no prediction.
4. **Prediction.** Linear interpolation of the exported quantile table in **log dose**, one `np.interp` per quantile in Python and the same arithmetic written out in MATLAB (index and weight; it replaced `interp1`, which stalled the per-burst call now and then). No sampling and no random state.
5. **Relative readout (optional).** `(D / D_ref)^β₁` at β₁'s 5th, 50th and 95th percentiles (M3a only); for D < D_ref the order reverses. Both doses must be inside the training range.
6. **Session handling** ([integration-spec §2, Controller layout](integration-spec.md#2-dose-one-definition)). Bursts are grouped by `Sub_Sonication_Index`; `B` is the first target's `NMPREs`, copied once; with no usable `NMPREs` there is no dose (and the window says so); a burst index that goes backwards rebuilds the state from the arrays; a different usable `NMPREs` replaces `B`; a carrier change restarts. The engine clamps `bigindex` to the arrays and never raises.

---

## 4. Stage 0 — the dose definition (this Mac, no MATLAB)

`scripts/dose_parity_check.py` reads every recording (through the replay cache of `fus.archive`) and writes [`results/online_dose/`](../../results/online_dose/README.md): `summary.json`, `parity.csv`, `parity_targets.csv`, `baseline_source.csv`, `nmcav_vs_dose.csv`, `window_sensitivity.csv`, `acquisition_settings.csv`, `acquisition_settings_varying.csv` and a README holding the numbers (~2 s once the cache exists). No figures. The script returns non-zero if T0.1 or T0.2 fail.

| Test | What | Criterion | Result (2026-12-09) |
|---|---|---|---|
| **T0.1 parity** | the engine's final dose vs `extract(...).to_dict()["cum_2nd_harmonic_xlsx"]`, all 145 recordings (143 targets); for the 47 imaged sonicated targets also vs [`doses.csv`](../../results/histology/slices/doses.csv) (Mouse 1 T1 summed over its three recordings) | relative error ≤ 1e-9 | **pass**: max 1.56e-15 on raw spectra and on the cached window; 1.56e-15 over the 47 imaged targets |
| **T0.2 gain** | multiply every spectrum by 0.1, 1, 10 | dose unchanged, ≤ 1e-12 | **pass**: max 1.89e-15 |
| **T0.3 `NMCavH2`** | port `ScopeTool_Decider.m:51–62` with `fdivider` and `Hcorrection` from the recording's own baseline bursts (`ScopeToolController.m:740–747`) and the template settings (`FreqRatios = [2 2 2.5 1.5]`, `W1 = 2000`); report each target's mean and sum of `nm_db` against its dose | none: a measured number for integration-spec §2 | Spearman of dose with the mean of `NMCavH2` over a target: +0.44 (±2000 Hz), +0.47 (±900 Hz); with the sum +0.86 and +0.85. The port against the older controller's stored `HH` × 20: median within-recording correlation 0.98 and 0.99 |
| **T0.4 baseline source** | recompute each target's dose with the baseline of the mouse's **first-fired** target (order from `data.niscope.tracktime`), as a session-level baseline would give | rule A3: median shift in log dose < 0.05, maximum < 0.15 | **not met**: median 0.065, 90th percentile 0.149, maximum 0.230 over 121 non-first targets. Through the M3a median: median 1.2 points of GFP+, at most 5.7. Decision and its basis: integration-spec §9, A3 |
| **T0.5 window** | ±381 Hz (training) vs ±900 Hz (`ControlTool.m`) and ±2000 Hz (`ScriptTemplate.m`) | none: shows why `NMbandH2` indices must not be reused | median shift in log dose 0.743 (±900 Hz) and 1.449 (±2000 Hz); target ranks agree (Spearman 0.993, 0.988) but the numbers do not |
| **T0.6 settings** | tabulate each recording's `data.niscope` sample rate, spectrum length, df, window/FFT type and receiver frequency, and the carrier | the table exists; compared with a live session in A2 | one value in every recording: carrier 837 kHz, df 19.0736 Hz, 131,072-bin spectra, `ffttype` 2, `fftaddwindow` 1, 5 MHz, 5 zero-volt bursts. 32 other fields vary (`acquisition_settings_varying.csv`) |

---

## 5. Stage 1 — replay GUI on this Mac (Python)

- **Script:** `scripts/sim_delivery_popup.py`. **Toolkit:** `PyQt6` + `matplotlib` (`FigureCanvasQTAgg`), both installed. The engine (§3) is importable without Qt, so tests need no display.
- **Models:** only `delivery_models.json`, the file MATLAB reads. No Python-only shortcut.

```text
+------------------------------------------------------------------------+
|  REPLAY BAR (not part of the production pop-up)                        |
|  Mouse: [ Mouse 7 v ]   Speed: [ 10x v ]   [ Play ][ Pause ][ Step ][ Reset ] |
|  Baseline: [ own target v ]   Ground truth: [ reveal at target end v ]  |
+------------------------------------------------------------------------+
|  DELIVERY READOUT (1:1 with DeliveryPredictorTool.m; layout in         |
|  integration-spec §5)                                                  |
|   Model: [ M3a ... v ]   Settings check: OK   Safety events: 0         |
|   CURRENT TARGET  SSN 3 · burst 72 / 120                               |
|     Dose so far: 1.94     If stopped now: ...  (50% / 90% bands)       |
|   [ trajectory plot: dose and predicted median vs burst; dashed green   |
|     line = measured GFP+ if revealed; tick = wideband event ]          |
|   SESSION TABLE: SSN · bursts · dose · events · prediction · measured* |
+------------------------------------------------------------------------+
```

**Stress and fault modes (CLI flags):**

| Flag | Checks |
|---|---|
| `--spectra-gain K` | dose unchanged (T0.2 live) |
| `--baseline-source {session,target}` | the A3 effect in the GUI. `session` (default) is all `NewScopeTool` can compute; `target` is the training convention |
| `--model {M3a,M2}`, `--speed {1x…100x,Max}`, `--reveal {end,never,always}`, `--relative`, `--seed` | model, replay speed, when the measured GFP+ sidecar shows (never an input), the odds line against the reference target, fault-injection seed |
| `--inject-nans P` | a fraction `P` of bursts set to NaN: no crash, no NaN output, `n_skipped` shown |
| `--drop-bursts P` | removes a fraction `P` of bursts, as a `BusyMode 'drop'` overrun would: dose falls by about `P`, no crash |
| `--settings {ok,wrong-carrier,wrong-df}` | the "not validated" state, no prediction |
| `--event-demo` | loads a recording with `interlock == True` in [`results/acoustic_eda/recordings.csv`](../../results/acoustic_eda/recordings.csv) (36 of 145); marks its `wb_event` bursts and shows the end-of-run `goal_reduced` flag |
| `--headless --mouse 7 --dump-csv out.csv` | no GUI, for `pytest`; prints one row per target and the post-replay comparison with the measured GFP+ |

**Measured on Mouse 7, `--headless` (2026-12-09):** `--spectra-gain 10`: every dose and quantile unchanged. `--inject-nans 0.05`: 9, 3, 7, 8, 3 and 1 bursts skipped (shown per target), doses 3–6% lower, no NaN anywhere. `--drop-bursts 0.02`: 761 of 777 bursts delivered, doses 0–2.5% lower. `--settings wrong-carrier`: "not validated", no number for any target (the replay cache holds only the band around the true 2·f₀, so a halved carrier's window is off it and there is no dose either). `--settings wrong-df`: "not validated", no prediction, the dose still shown.

---

## 6. Stage 2 — the production MATLAB code, no hardware

**Replay structs.** Two routes:

- **A (on a MATLAB machine):** reuse the lab's `ConvertOldScopeToolFiles.m` for the *mapping*. It splits an old recording into `NMPREs` (the first `DummyBursts`) and `NMs`, and derives `f`, `f_0`, `FreqShowij`, the band indices, `fdivider` and `Hcorrection`. It is a script with seven hard-coded `H:\DATA\Example ScopeTool Data\...` paths (five loads, two saves), and it reads spectra from `data.posx.data(i).rawdata.ff(k).data0`, whereas our recordings keep them in `data.niscope.ff(k).data0` ([`extract.py:263–266`](../../src/fus/extract.py)). So it needs a loader change as well as new paths; the lab should say whether our files can be converted as they are.
- **B (this Mac):** `scripts/export_replay_mat.py` writes `matlab/replay_data/replay_mouse07.mat` (and `08`) with `scipy.io.savemat`, holding only what the tool reads: `NMs` (the `FreqShowij` subset), `NMPREs`, `f`, `f_0`, `Sub_Sonication_Index`, `Burst_Number`, `NMVoltageHistory`, `T_in_Sonication`, `NUMWBevents`, `Cycle`, `DummyBursts`. The mapping is ours, not the lab's.

**Harness (`matlab/sim_replay_newscopetool.m`).** Declares the controller's globals, loads a replay struct, and feeds the bursts one at a time into `parameters` the way the controller lays them out (a block per target, `NMPREs` for the first target only), calling `DeliveryPredictorTool('Update')` at the `NAcquireBeforeUpdate` cadence, directly or from a MATLAB `timer` with `BusyMode 'drop'`. It supports Play, Pause and Speed, closing and reopening the window mid-replay, a hook call only every n-th burst, and fault injection (`Fault`: 5% NaN bursts, 2% bursts never delivered, wrong carrier). Before and after every `Update` it snapshots `parameters`, `niscope` and `AWG` and asserts `isequaln` (arrays full of NaN, as the controller's are, are never `isequal` to themselves).

With `'Decider'` it also does what the controller does around line 577: stores the burst, calls `feval(parameters.CONTROLLERNAME, bigindex, index)`, clamps the voltage to `[0, MAXVoltage]`, keeps it, and ends a target whose `status` became 4 (the controller stops the timer at its next tick, so the replay stops feeding that target). `'stub'` is a test stand-in for the lab's decider (`matlab/harness_only/StubLabDecider.m`); `'dose'` is `ScopeTool_Decider_Dose` wrapped around it. Further options: `DoseLimit`, `PrintEvery`, `Hook` (decider alone, without the pop-up), `ColdStart` (skip the warm-up), `StageFail` (break a field the dose stage needs, to test the switch-off) and `LimitRaw` (assign a bad value verbatim to `NMmaxDose`); the file's header lists them all.

**The lab's own decider (`matlab/check_real_decider.m`).** When the lab's `NewScopeTool/` folder is next to the project (git-ignored; the check is skipped without it), this runs the lab's `ScopeTool_Decider.m` with the controller's own band definitions (`get_frequency_bands`) on spectra made up here (a noise floor, a 2nd-harmonic bump that follows the commanded voltage, one wideband burst), twice with the same random draws: plain, and under `ScopeTool_Decider_Dose`. The voltage must be the same on every burst and every `parameters` field except our `NMDose*` fields must be the same. The lab's decider calls `nanmean` and `nansum` (Statistics Toolbox), which this MATLAB does not have, so two harness-only stand-ins in `matlab/harness_only/shims/` are put on the path for that run; they are never installed. This shows that our wrapper works around the lab's code. It does not test the physics (the spectra are invented), the lab's controller, its timer, its GUI or its hardware calls, none of which ran.

**Parity (`matlab/verify_parity.m`).** Runs `dose_update.m` and `predict_delivery_core.m` over the 47 sonicated targets of Mice 1–8 for M3a and M2 and writes `matlab_parity_out.csv`. `tests/test_delivery_models_parity.py` compares it with the Python engine. Both sides read the same table and interpolate linearly in log dose, so the criteria are tight.

**All Stage 2 checks (`matlab/run_checks.m`).** One script, 33 checks, `matlab -batch "cd matlab; run_checks"`; it writes [`matlab_checks.json`](../../results/online_dose/matlab_checks.json) and `matlab_parity_out.csv` and raises an error if any check fails. They cover Python–MATLAB parity, the globals, `gcf` and `gca`, closing and reopening the window, the timer, faults, the settings guard, a corrupt and a crossing-quantile models file, hook timing, the decider (same voltage as the base decider on every burst and no `parameters` field changed but `NMDose*`; stored dose equal to Python at every burst; agreement with the pop-up), the dose stop and its bad inputs, an error inside our stage, the warm-up and the cold start, decider timing, the lab's own decider, and the Code Analyzer.

---

## 7. Stage 3 — `NewScopeTool` simulate mode on the lab PC

1. Put the eight files into `NewScopeTool/`: `DeliveryPredictorTool.m`, `ScopeTool_Decider_Dose.m`, `dose_update.m`, `predict_delivery_core.m`, `delivery_guard.m`, `delivery_text.m`, `load_delivery_models.m` and `delivery_models.json` (`scripts/install_newscopetool_readout.py` copies them and applies the hook; it has been run on scratch copies only, and the lab may copy by hand instead).
2. The lab reviews and applies `matlab/hook.patch`, the one line from [integration-spec §1](integration-spec.md#1-how-newscopetool-runs-a-burst-and-where-the-hook-goes).
3. Start `NewScopeToolStart` in simulate mode. That mode is keyed to the computer name (`PHS011269`), so the lab adds a case for its PC or the run is on that machine.
4. **Run 1, the lab's decider and the pop-up.** A 6-target mock sonication, 120 bursts per target. Simulate-mode spectra are random noise, so this stage tests **wiring, timing and crash safety, not numbers**, except one: normalised ratios sit near 1, the dose stays near (5 + 120) / 10⁴ ≈ 0.012, and the settings guard or the range guard must fire and no number is shown. (The template's carrier and bin width, 0.2743 MHz and 33.3 Hz, are not the models' 837 kHz and 19.07 Hz, so with those settings it is the settings guard that should fire.)
5. **Run 2, our decider.** In the Controller Script, after the `ScopeToolController` line, set `parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';` and call `ScopeTool_Decider_Dose;` once (the warm-up; [`matlab/README.md`](../../matlab/README.md)). Repeat the run and compare it with run 1: the same voltages, the `NMDose*` fields saved with the session, the console line every 10th burst, time per burst, tick spacing, no extra dropped ticks, and a SONICATE that follows a change in the number of targets still using our decider (integration-spec §1, A13).
6. **Run 3, the dose stop, only if the lab agrees to try it.** Exercising `parameters.NMmaxDose` in simulate mode needs a session the settings guard accepts, because the stop is not applied while the guard fails: a carrier of 837 kHz and 19.07 Hz bins, as the recordings have, which the lab says whether simulate mode can be set to. A limit just below the mock sessions' dose then ends each target at its first burst at or above it, with 0 V, and the controller must go on to the next target the way it does after its own `NMmaxHsum` rule (integration-spec §9, A15).

---

## 8. Acceptance checklist (before any live animal)

Results are from 2026-12-09, on this Mac, and come from the files named. A row marked **open** has not been done.

| Stage | Test | Pass criterion | Result |
|---|---|---|---|
| **0** | T0.1 parity: all 145 recordings (143 targets), and the 47 imaged targets against [`doses.csv`](../../results/histology/slices/doses.csv) | relative error ≤ 1e-9 | **pass**, 1.6e-15 |
| **0** | T0.2 gain invariance | ≤ 1e-12 | **pass**, 1.9e-15 |
| **0** | T0.4 baseline source | rule A3 met, or the decision recorded in integration-spec §9 | **not met**: median 0.065 against 0.05, maximum 0.230 against 0.15. Accept-with-disclosure is proposed in integration-spec §9 A3 and **waits for the lab** |
| **1** | M3a table vs frozen [`predictions.csv`](../../burst_ml/results/external_m7_m8/predictions.csv) (12 targets, q05–q95) | every difference ≤ 0.5 percentage point (the frozen quantiles are Monte Carlo) | **pass**, at most 0.25 (rms 0.07); `tests/test_online_dose.py` |
| **1** | M2 table vs the same file | every difference ≤ 6 points. M2 has no animal effect, so `predict` draws one beta-binomial sample per posterior draw ([`loao.py:76`](../../burst_ml/bml/loao.py)): the frozen M2 quantiles come from 1,000 draws, with sampling error of roughly 0.3 to 1.5 points (s.d., q05 to q95; scratch check). The table is the more accurate of the two | **pass**, at most 5.1 (rms 1.1) |
| **1** | table rebuilt with a second seed | agrees with the first to ≤ 0.2 point | **pass**, 0.113 (M3a) and 0.086 (M2) with 4,000 replicates; 1,000 replicates gave 0.22 for M3a and failed |
| **1** | `--inject-nans 0.05`, `--drop-bursts 0.02`, `--settings wrong-carrier` | no crash, no NaN output, expected dose change, guard text shown | **pass** (§5, Mouse 7, headless) |
| **1** | interactive check on Mice 7 and 8 (a person; agents here cannot see figures) | model switch is smooth, the range guard greys the numbers, bands and the wideband tick render | **open** |
| **2** | `verify_parity.m`, 49 recordings (47 targets) × 2 models | dose relative error ≤ 1e-9; quantile absolute error ≤ 1e-9 | **pass**, 4.2e-16 and 1.7e-16 |
| **2** | `isequaln` of the globals across a full replay, window open | always true | **pass**, Mouse 7 (777 bursts) and Mouse 8 (582) |
| **2** | close and reopen mid-replay | the whole history up to `bigindex` is backfilled | **pass**, 89 of 89 points; final text identical to a window never closed |
| **2** | hook time with the window open (hidden figure), 99.9th percentile and maximum | ≤ 5% of `Cycle` (1 s) | **pass**: median 14 µs, 99.9th 1.1 ms, max 1.3 ms = 0.13% (varies a little from run to run) |
| **2** | decider vs the base decider, Mice 7 and 8 | same voltage on every burst; no `parameters` field changed but `NMDose*` | **pass** |
| **2** | decider's stored dose and quantiles vs Python | dose ≤ 1e-9 relative at every burst; quantiles equal the lookup | **pass**: 4.8e-16 (Mouse 7), 6.7e-16 (Mouse 8) |
| **2** | decider call time (base plus dose layer) | 99.9th percentile ≤ 5% and maximum ≤ 10% of `Cycle` | **pass**: median 48 µs (the stand-in alone 6), 99.9th 0.93 ms, max 1.28 ms = 0.13% |
| **2** | first call without the warm-up | reports that it started the readout; same results | **pass**: 22 ms here (Java already running). A cold MATLAB has not been timed in a check |
| **2** | dose stop at 1.0 on Mouse 7 | exactly the targets that reach it end, at the first burst at or above it, with 0 V; the others untouched | **pass**: S1 at burst 103 (dose 1.00), S3 at 52 (1.01), S4 at 160 (1.01) |
| **2** | bad limits (NaN, Inf, 0, negative, text, a vector, a logical); wrong carrier with a limit set; an error inside our stage | no stop, or not applied, or one warning and off; voltages unchanged | **pass** |
| **2** | the lab's own `ScopeTool_Decider.m` under ours, made-up spectra, 2 targets, 80 bursts | same voltage and same fields as plain | **pass**: 33 wideband crossings and the decider's branches 0, 1, 2, 6 and 8 reached; with the harness-only `nanmean`/`nansum` |
| **3** | run 1 (§7): 6-target mock run, the lab's decider and the pop-up | hook time max and 99.9th percentile ≤ 5% of `Cycle`; bursts fired per target and tick spacing identical to a run without the hook; no errors on close; a corrupted `delivery_models.json` disables the tool and the sonication is unaffected; a guard fires and no number is shown | **open** |
| **3** | run 2: the same with `ScopeTool_Decider_Dose` selected | same voltages as run 1; `NMDose*` saved; no extra dropped ticks; the decider survives a re-initialise or the pop-up says it did not | **open** |
| **3** | run 3: the dose stop (lab's decision) | the target ends at the first burst at or above the limit, the controller moves on as after `NMmaxHsum` | **open** |
