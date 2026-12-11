# Local Simulation & Replay Spec — NewScopeTool Delivery Readout

> **Status:** v5, 2026-12-10. Stages 0–2b are built and were run on this Mac (§8 gives each result), including the decider `ScopeTool_Decider_Dose.m`, on made-up spectra the lab's own decider, and, in Stage 2b, the lab's own controller with an emulated scope, AWGs and motor. Stage 3 and a person's look at the Stage 1 window are open. [integration-spec.md](integration-spec.md) §11 lists what changed from v1 to v3, in v4 and in v5.
> **Companion:** [integration-spec.md](integration-spec.md): dose definition (§2), models and export (§3), hazards (§6).
> **Goal:** check the delivery readout (the read-only pop-up, and the same numbers inside the controller's decider) **without ultrasound hardware**, in five steps: **Stage 0** the dose definition, on this Mac, no MATLAB; **Stage 1** a replay GUI on this Mac (Python); **Stage 2** the production MATLAB code against replayed sessions (MATLAB R2026b is installed on this Mac); **Stage 2b** the lab's own controller on this Mac with the devices emulated; **Stage 3** on the lab PC.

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
6. **Session handling** ([integration-spec §2, Controller layout](integration-spec.md#2-dose-one-definition)). Bursts are grouped by `Sub_Sonication_Index`. Each target's baseline is fixed when the target starts: the one `ScopeTool_Decider_Dose` recorded for it (`NMDoseBaseline`) if there is one, else the latest usable `NMPREs` seen (the zero-volt bursts of the target's press). A later, different `NMPREs` applies to targets that start after it and never to one that has started; a target fired again (first burst or `parameters.StartTime` changed) takes the baseline current then. With no usable `NMPREs` and no record there is no dose (and the window says so); a burst index that goes backwards rebuilds the state from the arrays; a carrier change restarts. The window is centred on 2·`NMDoseF0` when the session sets it, else 2·`f_0`. The engine clamps `bigindex` to the arrays and never raises. The Python twin (`src/fus/online.py`) keeps the same rules; the replay (`replay.py`) offers the first target's baseline (`session`, a whole session fired in one press) or each recording's own (`target`, training).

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
| `--model {BubbleBeat,M3a,M2}` (default: the models file's first, BubbleBeat), `--speed {1x…100x,Max}`, `--reveal {end,never,always}`, `--relative`, `--seed` | model, replay speed, when the measured GFP+ sidecar shows (never an input), the odds line against the reference target, fault-injection seed |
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

**Per-target baselines (`matlab/check_baselines.m`).** Five targets in two SONICATE presses and then target 2 again in a third, built the way the controller does it (`NMPREs` zeroed before every target, refilled before a press's first target, each target's block in its own columns, `StartTime` set as the target starts). At every burst the stored dose and the pop-up's equal the formula with the baseline of the target's own press; the second press and the re-run leave the other targets alone; `NMDoseBaseline` and `NMDoseBaselineN` hold each target's baseline; the window's `Reset` and a `clear ScopeTool_Decider_Dose` in target 5 give back every dose from the records; without the dose decider a `Reset` leaves no dose, not a wrong one, for earlier presses' targets, and the right one for the next press. The Python twin has the same cases in `tests/test_online_dose.py`, including recorded spectra replayed into a new session (identical spectra, new firing).

**One saved session (`matlab/check_session_file.m`).** Reads a file the controller's Save wrote (`curparameters`, `curniscope`) and reports the acquisition against the training one, whether the spectra are linear amplitudes, the guard's verdict and, if the dose decider ran, whether the doses recomputed from the file equal the stored ones. `run_checks` builds four such files from a Mouse 7 replay (a good one, the same in dB, one with no records, one with the lab's 6.25 MHz settings) and checks each verdict. This is what someone on the lab PC runs on a real file (integration-spec A2).

**Parity (`matlab/verify_parity.m`).** Runs `dose_update.m` and `predict_delivery_core.m` over the 47 sonicated targets of Mice 1–8 for M3a and M2 and writes `matlab_parity_out.csv`. `tests/test_delivery_models_parity.py` compares it with the Python engine. Both sides read the same table and interpolate linearly in log dose, so the criteria are tight.

**BubbleBeat (`matlab/check_bubblebeat.m`).** The default model's features and lookup against Python's (`fus.bubble`, the `py_bb_*` fields of the replay files) at every burst of Mice 1–8; that the features at a burst are the same computed from the columns up to it as from the whole session; and that `usebl`, `FreqRatios`, `ReceiverFreq` and missing levels each give one reason for no number. `tests/test_bubble.py` holds the Python side to the training features: at the end of each target of Mice 1–8 the live `u3c`, `dz7` and `dz8` equal the ones `final_model/live.py` was fit on.

**All Stage 2 checks (`matlab/run_checks.m`).** One script, 48 checks, `matlab -batch "cd matlab; run_checks"`; it writes [`matlab_checks.json`](../../results/online_dose/matlab_checks.json) and `matlab_parity_out.csv` and raises an error if any check fails. They cover Python–MATLAB parity, the globals, `gcf` and `gca`, closing and reopening the window, the timer, faults, the settings guard, a corrupt and a crossing-quantile models file, hook timing, the decider (same voltage as the base decider on every burst and no `parameters` field changed but `NMDose*`; stored dose equal to Python at every burst; agreement with the pop-up), the dose stop and its bad inputs, an error inside our stage, the warm-up and the cold start, decider timing, the lab's own decider, the switch-off message with every warning off, per-target baselines and recovery, the saved-session check, the window centre with and without `NMDoseF0`, BubbleBeat (parity, the decider and the pop-up with it as the default, NaN bursts, hook time), and the Code Analyzer.

---

## 6b. Stage 2b — the lab's controller on this Mac, devices emulated

`scripts/newscopetool_trial.py` copies the lab's `NewScopeTool/` to a temporary folder (the lab's is never edited), installs the readout into the copy with the installer, writes a trial Controller Script from the lab's `ScriptTemplate_H3.m`, runs `matlab/harness_only/newscopetool_trial/run_newscopetool_trial.m` and keeps [`newscopetool_trial.json`](../../results/online_dose/newscopetool_trial.json). Everything the controller does between "SONICATE pressed" and "file saved" is the lab's code: `start_stop`, `getDummys`, the per-target timer, `sonication_data`, `feval(parameters.CONTROLLERNAME)`, the hook, the pop-up, SaveAll. Stand-ins replace only what needs Windows or hardware: the PicoScope read (it serves Mouse 7's recorded spectra: the zero-volt bursts when `getDummys` asks, the recorded burst of (target, burst) when `sonication_data` asks, told apart by the caller's line number), the motor, two Image Processing Toolbox functions used at start-up, and the Statistics Toolbox's `nanmean`, `nansum`, `nanmax` and `nanstd`. The AWG calls are the lab's `AWG simulate` no-ops and text files. It runs as the 2XD computer (two AWGs); with one AWG the controller stops at its own `error('NATHAN NEEDS TO CODE THIS')`. [`matlab/harness_only/newscopetool_trial/README.md`](../../matlab/harness_only/newscopetool_trial/README.md) lists every stand-in and every trial-only change to the copy (the acquisition set to training's 5 MHz × 150,000, `NBurstsForSonication` 52, `Cycle` 0.05 s, and R2026b's colon rule met in 7 places).

- **A: six presses, one target each,** each press's zero-volt bursts scaled differently. Pass criteria: stored doses equal to the formula on the controller's own columns, target 1 equal to Python's replayed dose at every burst, the pop-up equal to the decider, the recorded baselines equal to the ones used.
- **B: one press over all six targets, `NMmaxDose` between the targets' doses.** Pass criteria: the targets that reach the limit end at the first burst at or above it and the press goes on to the next target; the others run to the end; stored doses equal to Python's.
- **C: the target list cut from six to four, then one press.** SONICATE asks "Number of targets changed" (a harness-only stand-in answers Yes) and the controller initialises again, as `ScopeToolController.m` 236–242 says it does. Pass criteria: `CONTROLLERNAME` is the lab's decider afterwards, the old session's records, stamps and stop bursts are still in `parameters`, the pop-up's doses equal the formula with *this* press's baseline (the press is at half the old level, so a window that trusted the old records would be off by half), no stop tag from the old session is shown, the controller row flags the armed limit as not active, and a session file saved afterwards lists all four targets as fired under another decider.
- **C2: the dose decider selected again, target 3 fired once more at twice the level.** Pass criteria: the dose stop ends target 3 at the first burst whose dose *at this press's baseline* reaches the still-armed limit (burst 26 at the old baseline, later at twice it); stored and pop-up doses equal the formula; only target 3's record is current; the other targets keep their own baselines; after the window's Reset the target 3 dose is right and the targets fired under the plain decider show none, not a wrong one.
- **D: STOP in the middle of a target.** The emulated scope sets `niscope.STOP` during target 2's twentieth read, as the button's callback does; the controller drops that burst (line 541, before the burst is stored). A press over targets 2 and 3 at another zero-volt level follows. Pass criteria: 52, 19 and 0 bursts stored after the STOP; after the second press 52 for every target, the partial firing gone, each target's dose equal to the formula with its own press's baseline, all records current.
- **The saved file** passes `check_session_file`.

It shows that our files work inside the lab's own control flow, that per-target baselines and records are right there, that `status = 4` ends the target, not the press, what the controller's re-initialise does to the decider and to what it stored, and that a STOP loses one burst and nothing else. It does not show the PicoScope or AWG drivers, a real FFT, Windows, the lab's MATLAB release, the lab's own settings or a person's look at the window.

---

## 7. Stage 3 — `NewScopeTool` simulate mode on the lab PC

0. **First, on the lab PC, with any session file a real run saved:** `check_session_file('<file>')` (30 seconds; [`matlab/README.md`](../../matlab/README.md)). Its verdict says whether the acquisition is training's, the spectra linear and the settings pass the guard. Also `ver`, to see the MATLAB release and toolboxes (integration-spec A20).
1. Put the eleven files into `NewScopeTool/`: `DeliveryPredictorTool.m`, `ScopeTool_Decider_Dose.m`, `dose_update.m`, `predict_delivery_core.m`, `bubble_update.m`, `predict_bubble_core.m`, `delivery_guard.m`, `delivery_text.m`, `load_delivery_models.m`, `delivery_models.json` and `check_session_file.m` (`scripts/install_newscopetool_readout.py` copies them and applies the hook; it has been run on scratch copies and the Stage 2b copy only, and the lab may copy by hand instead).
2. The lab reviews and applies `matlab/hook.patch`, the one line from [integration-spec §1](integration-spec.md#1-how-newscopetool-runs-a-burst-and-where-the-hook-goes).
3. Start `NewScopeToolStart` in simulate mode. That mode is keyed to the computer name (`PHS011269`), so the lab adds a case for its PC or the run is on that machine. (In the copy we have, `Devices/niscope simulate/` lacks `MyniScopeReadFFTnew.m`, which the controller calls, so simulate mode may not acquire there; Stage 2b's emulated read is one way around it.)
4. **Run 1, the lab's decider and the pop-up.** A 6-target mock sonication, 120 bursts per target. Simulate-mode spectra are random noise, so this stage tests **wiring, timing and crash safety, not numbers**, except one: normalised ratios sit near 1, the dose stays near (5 + 120) / 10⁴ ≈ 0.012, and the settings guard or the range guard must fire and no number is shown. (The template's carrier and bin width, 0.2743 MHz and 33.3 Hz, are not the models' 837 kHz and 19.07 Hz, so with those settings it is the settings guard that should fire.)
5. **Run 2, our decider.** In the Controller Script, after the `ScopeToolController` line, set `parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';` (and `parameters.NMDoseF0 = AWG.AWG1.Frequency;` in a two-AWG script) and call `ScopeTool_Decider_Dose;` once (the warm-up; [`matlab/README.md`](../../matlab/README.md)). Repeat the run and compare it with run 1: the same voltages, the `NMDose*` fields saved with the session, the console line every 10th burst, time per burst, tick spacing, no extra dropped ticks, and a SONICATE that follows a change in the number of targets still using our decider (integration-spec §1, A13).
6. **Run 3, the dose stop, only if the lab agrees to try it.** Exercising `parameters.NMmaxDose` in simulate mode needs a session the settings guard accepts, because the stop is not applied while the guard fails: a carrier of 837 kHz and 19.07 Hz bins, as the recordings have, which the lab says whether simulate mode can be set to. A limit just below the mock sessions' dose then ends each target at its first burst at or above it, with 0 V, and the controller must go on to the next target the way it does after its own `NMmaxHsum` rule (integration-spec §9, A15; Stage 2b showed this with emulated devices).

---

## 8. Acceptance checklist (before any live animal)

Results are from 2026-12-09 and 2026-12-10, on this Mac, and come from the files named. A row marked **open** has not been done.

| Stage | Test | Pass criterion | Result |
|---|---|---|---|
| **0** | T0.1 parity: all 145 recordings (143 targets), and the 47 imaged targets against [`doses.csv`](../../results/histology/slices/doses.csv) | relative error ≤ 1e-9 | **pass**, 1.6e-15 |
| **0** | T0.2 gain invariance | ≤ 1e-12 | **pass**, 1.9e-15 |
| **0** | T0.4 baseline source | rule A3 met, or the decision recorded in integration-spec §9 | **not met**: median 0.065 against 0.05, maximum 0.230 against 0.15. Accept-with-disclosure is proposed in integration-spec §9 A3 and **waits for the lab** |
| **0** | T0.5b window centre: the two-AWG scripts store `f_0` as the mean of F and F + 31 Hz, training stored F | report only | the window's centre bin moves up 2 bins: median \|Δ log dose\| 0.0101 per recording (max 0.0370); M3a median moves 0.19 points (max 0.86). `parameters.NMDoseF0 = AWG.AWG1.Frequency` removes it |
| **0** | A2, scale: the stored training spectra against the PicoScope code's formula applied to the stored waveforms (`scripts/check_training_fft.py`) | relative difference in the 2nd-harmonic window ≤ 1e-9 | **pass**, at most 8e-14 (Mice 1, 7, 8 and 24; 576 bursts; [`training_fft_check.csv`](../../results/online_dose/training_fft_check.csv)) |
| **1** | M3a table vs frozen [`predictions.csv`](../../burst_ml/results/external_m7_m8/predictions.csv) (12 targets, q05–q95) | every difference ≤ 0.5 percentage point (the frozen quantiles are Monte Carlo) | **pass**, at most 0.25 (rms 0.07); `tests/test_online_dose.py` |
| **1** | M2 table vs the same file | every difference ≤ 6 points. M2 has no animal effect, so `predict` draws one beta-binomial sample per posterior draw ([`loao.py:76`](../../burst_ml/bml/loao.py)): the frozen M2 quantiles come from 1,000 draws, with sampling error of roughly 0.3 to 1.5 points (s.d., q05 to q95; scratch check). The table is the more accurate of the two | **pass**, at most 5.1 (rms 1.1) |
| **1** | table rebuilt with a second seed | agrees with the first to ≤ 0.2 point | **pass**, 0.113 (M3a) and 0.086 (M2) with 4,000 replicates; 1,000 replicates gave 0.22 for M3a and failed |
| **1** | `--inject-nans 0.05`, `--drop-bursts 0.02`, `--settings wrong-carrier` | no crash, no NaN output, expected dose change, guard text shown | **pass** (§5, Mouse 7, headless) |
| **1** | interactive check on Mice 7 and 8 (a person; agents here cannot see figures) | model switch is smooth, the range guard greys the numbers, bands and the wideband tick render | **open** |
| **2** | `verify_parity.m`, 49 recordings (47 targets) × 2 models | dose relative error ≤ 1e-9; quantile absolute error ≤ 1e-9 | **pass**, 4.2e-16 and 1.7e-16 |
| **2** | BubbleBeat (`check_bubblebeat.m`): features and quantiles, MATLAB vs Python, every burst of Mice 1–8 | features ≤ 1e-9, quantiles ≤ 1e-12, no flag or status differs; a burst's features need nothing after it | **pass**: features 0, quantiles 1.1e-16, 0 mismatches over 5,854 bursts |
| **2** | the decider with BubbleBeat (its default), Mice 7 and 8 | same voltage as the base decider on every burst, only its own fields; stored level and sync terms, states and quantiles equal Python's at every burst | **pass**: terms 0, quantiles ≤ 3.3e-16, 0 mismatches |
| **2** | `isequaln` of the globals across a full replay, window open | always true | **pass**, Mouse 7 (777 bursts) and Mouse 8 (582) |
| **2** | close and reopen mid-replay | the whole history up to `bigindex` is backfilled | **pass**, 89 of 89 points; final text identical to a window never closed |
| **2** | hook time with the window open (hidden figure), 99.9th percentile and maximum | ≤ 5% of `Cycle` (1 s) | **pass**: median 22 µs, 99.9th 1.5 ms, max 2.0 ms = 0.20% (last run; the maximum moves with the machine's load, 1.3 to 2.0 ms over the runs of this work) |
| **2** | decider vs the base decider, Mice 7 and 8 | same voltage on every burst; no `parameters` field changed but `NMDose*` | **pass** |
| **2** | decider's stored dose and quantiles vs Python | dose ≤ 1e-9 relative at every burst; quantiles equal the lookup | **pass**: 4.8e-16 (Mouse 7), 6.7e-16 (Mouse 8) |
| **2** | decider call time (base plus dose layer) | 99.9th percentile ≤ 5% and maximum ≤ 10% of `Cycle` | **pass**: median 61 µs (the stand-in alone 7), 99.9th 2.3 ms, max 4.9 ms = 0.49% (last run; the maximum was 1.3 to 4.9 ms over the runs of this work, with other jobs running on the Mac in the last) |
| **2** | first call without the warm-up | reports that it started the readout; same results | **pass**: 22 ms here (Java already running). A cold MATLAB has not been timed in a check |
| **2** | dose stop at 1.0 on Mouse 7 | exactly the targets that reach it end, at the first burst at or above it, with 0 V; the others untouched | **pass**: S1 at burst 103 (dose 1.00), S3 at 52 (1.01), S4 at 160 (1.01) |
| **2** | bad limits (NaN, Inf, 0, negative, text, a vector, a logical); wrong carrier with a limit set; an error inside our stage | no stop, or not applied, or one warning and off; voltages unchanged | **pass** |
| **2** | the lab's own `ScopeTool_Decider.m` under ours, made-up spectra, 2 targets, 80 bursts | same voltage and same fields as plain | **pass**: 33 wideband crossings and the decider's branches 0, 1, 2, 6 and 8 reached; with the harness-only `nanmean`/`nansum` |
| **2** | per-target baselines (`check_baselines.m`): 5 targets in 2 SONICATE presses, then target 2 again | at every burst the stored dose and the pop-up's equal the formula with the baseline of the target's own press; the other targets are untouched; `NMDoseBaseline(N)` hold each target's baseline | **pass** (0 and 0) |
| **2** | mid-session recovery: the window's `Reset` and `clear ScopeTool_Decider_Dose` in target 5 | every dose given back from the records; without the dose decider no dose for earlier presses' targets, never a wrong one, and the right one for the next press | **pass** |
| **2** | a re-initialised controller (`check_baselines.m`): the plain decider back, the old session's records, stamps and stop burst left in `parameters`, one new press at another zero-volt level | each target's dose equals the formula with the new press's baseline; no stop tag from the old session; a current one is shown | **pass**; with an engine that trusts every record the doses and the tag fail |
| **2** | the dose decider selected in the middle of a firing | clears what an earlier firing left for the target (stop burst, baseline), stamps the firing, and its doses use the zero-volt bursts the controller has then | **pass**; with a decider that clears only at a target's first burst the clearing and the stamp fail |
| **2** | the stamp rule (`dose_update('current')`) | equal stamp and `StartTime`: current; different, missing or too short: not; no field or no `StartTime`: trusted | **pass** |
| **2** | `check_session_file` on four files built from a Mouse 7 replay (good; the same in dB; without records; with the lab's 6.25 MHz settings) | good: "spectra and settings as in training" and recomputed doses equal the stored ones (≤ 1e-9); dB flagged; no records said; the lab's settings flagged (acquisition and bin width) | **pass**, 5.7e-16 |
| **2** | every warning off, as `NewScopeToolStart` leaves MATLAB, and a failure injected in the dose stage | the switch-off message is still printed and `lastwarn` names it | **pass** |
| **2b** | A: six presses, one target each, a different zero-volt scale per press, in the lab's controller (`scripts/newscopetool_trial.py`) | stored doses equal the formula on the controller's own columns (≤ 1e-12); target 1 equals Python's replayed dose at every burst; the pop-up equals the decider; the recorded baselines equal the ones used | **pass**: 5.3e-16, 2.8e-16, 0 and 2.6e-16 ([`newscopetool_trial.json`](../../results/online_dose/newscopetool_trial.json)) |
| **2b** | B: one press over six targets, `NMmaxDose` 0.437 (between the targets' doses at burst 52) | the targets that reach it end at the first burst at or above it, with 0 V, and the press goes on to the next target; the others run to burst 52; stored doses equal Python's | **pass**: last bursts 44, 52, 26, 52, 27, 52; stop bursts 44, 0, 26, 0, 27, 0; 4.8e-16 |
| **2b** | C: the target list cut to four, the controller initialises again, one press (`scripts/newscopetool_trial.py`) | as above | see the committed `newscopetool_trial.json`: the line below gives its numbers |
| **2b** | the session file SaveAll wrote, through `check_session_file` | "spectra and settings as in training" | **pass**, 2e-16 (the controller's screenshot `print` after the save fails on R2026b: a lab-code issue) |
| **2b** | pop-up `Update` time inside the controller's timer, window open, no burst dropped | maximum ≤ 5% of the lab's 1 s `Cycle` (the trial's `Cycle` was 0.05 s) | **pass**: median 0.14 ms, maximum 11 ms = 1.1% of 1 s in the committed run (maxima 11 to 39 ms over four runs, up to 3.9% of 1 s); 565 of 565 bursts served |
| **3** | run 0: `check_session_file` on one session file saved on the lab PC; `ver` | "spectra and settings as in training"; a release with `jsondecode` | **open** |
| **3** | run 1 (§7): 6-target mock run, the lab's decider and the pop-up | hook time max and 99.9th percentile ≤ 5% of `Cycle`; bursts fired per target and tick spacing identical to a run without the hook; no errors on close; a corrupted `delivery_models.json` disables the tool and the sonication is unaffected; a guard fires and no number is shown | **open** |
| **3** | run 2: the same with `ScopeTool_Decider_Dose` selected | same voltages as run 1; `NMDose*` saved; no extra dropped ticks; the decider survives a re-initialise or the pop-up says it did not | **open** |
| **3** | run 3: the dose stop (lab's decision) | the target ends at the first burst at or above the limit, the controller moves on as after `NMmaxHsum` | **open** |
