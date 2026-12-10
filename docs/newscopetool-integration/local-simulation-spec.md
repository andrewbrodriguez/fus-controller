# Local Simulation & Replay Spec — NewScopeTool Delivery Readout

> **Status:** Draft v2, 2026-12-09 ([integration-spec.md](integration-spec.md) §11 lists what changed from v1).
> **Companion:** [integration-spec.md](integration-spec.md): dose definition (§2), models and export (§3), hazards (§6).
> **Goal:** check the read-only delivery readout **without ultrasound hardware**, in four steps: **Stage 0** the dose definition, on this Mac, no MATLAB; **Stage 1** a replay GUI on this Mac (Python); **Stage 2** the production MATLAB code against replayed sessions; **Stage 3** inside `NewScopeTool`'s simulate mode on the lab PC.

---

## 1. Why a dedicated simulator

`NewScopeTool` has a simulate mode (`Devices/niscope simulate/`), but it cannot test a delivery readout:

1. **Random noise, not bubbles.** `MyniScopeReadFFT.m` fills each spectrum with `rand(1, ffN)` (lines 56–57): no harmonic ramp, no plateau, no wideband events.
2. **Windows plumbing.** The folder ships `.mexw64` binaries, `NewScopeToolStart.m` hard-codes `H:\waveforms`, and simulate mode is chosen by `getenv('COMPUTERNAME')` (the `PHS011269` case, Nathan's machine).
3. **No MATLAB on this Mac.** `.venv/bin/python` has `PyQt6`, `matplotlib` 3.11, `scipy` 1.18 and `fus.archive`.

The simulator replays **the recordings the models were fit on**, read straight out of `data/acoustic/US_Data.zip` through `fus.archive` (the zip is the only copy: never unpack it, per `AGENTS.md`).

---

## 2. Replay stream and packet schema

Stage 0 and Stage 1 (Python) and Stage 2 (MATLAB) consume the same per-burst stream, built with [`fus.archive`](../../src/fus/archive.py) and [`fus.extract`](../../src/fus/extract.py).

| Field | Type | Meaning |
|---|---|---|
| `mouse` | int 1–24 | Mice 1–8 also have histology; 9–24 are acoustic only |
| `ssn` | int 1–6 | `TargetN` = position N for Mice 2–24; Mouse 1 follows [`data/README.md`](../../data/README.md) (default demos use Mice 7 and 8) |
| `burst` | int | 1-based index within the recording; the zero-volt baseline bursts come first |
| `is_baseline` | bool | one of the first `n_baseline` bursts |
| `t_sec` | float | `burst / prf_hz` (`Recording.burst_times`) |
| `voltage` | float | AWG1 drive voltage (`Recording.drive_voltage[:, 0]`) |
| `spectrum_band` | float[41] | linear magnitudes in the 2nd-harmonic window: what `NMs(W, :)` holds live |
| `area_h2` | float | `sum(spectrum_band)` |
| `baseline_B` | float | mean `area_h2` over the baseline bursts |
| `h2_norm` | float | `area_h2 / baseline_B` |
| `dose_k` | float | causal running dose, `(5 + cumsum(h2_norm over sonicating bursts)) / 1e4` |
| `wb_norm` | float | normalised wideband area (`area_wb`), the project's definition |
| `wb_event` | bool | `wb_norm ≥ 0.1`, the wideband safety level in the manuscript's Methods; a **proxy** for `NewScopeTool`'s `NUMWB` |
| `goal_reduced` | bool | recording-level: the older controller stepped its goal down (`Recording.goal_was_reduced`). No per-burst timing of that exists |
| `nm_db` | float | Stage 0 only: `NewScopeTool`'s per-burst metric computed from the same spectrum |

**Ground-truth sidecar (Mice 1–8), post-replay only, never fed to a model.** From [`results/histology/slices/cumulative_dose_delivery.csv`](../../results/histology/slices/cumulative_dose_delivery.csv): `gfp_fraction` (pipeline B, ΣGFP+ ÷ ΣNeuN) and `gfp_area_mm2` (pipeline A), with `dose` and `n_sonications`. Region follows the study design in the manuscript: T1/T4 anterior striatum, T2/T5 lateral striatum/cortex, T3/T6 thalamus; T1–T3 right.

---

## 3. The online engine (shared by Python and MATLAB)

1. **Settings check.** Requirements come from `delivery_models.json`: carrier within 1% of 837 kHz, df within 1% of 19.07 Hz, at least 3 baseline bursts. Failing any → "not validated for these settings", no prediction.
2. **Dose.** Exactly [integration-spec §2](integration-spec.md#2-dose-one-definition): window `W` = 41 bins around the bin nearest 2·f₀; `B` from the baseline bursts; `dose_k = (5 + Σ_{j≤k} A_j/B) / 1e4`.
3. **Guards.** A burst whose `A_j` is NaN or ≤ 0, or any burst while `B` is unavailable or ≤ 0, contributes nothing and is counted in `n_skipped`, shown in the status line. The engine never outputs NaN. Below 0.34 or above 3.33 → "outside range", no prediction.
4. **Prediction.** Linear interpolation of the exported quantile table in **log dose**, one `np.interp` / `interp1(...,'linear')` per quantile. No sampling and no random state.
5. **Relative readout (optional).** `(D / D_ref)^β₁` at β₁'s five quantiles; for D < D_ref the quantile order reverses.

---

## 4. Stage 0 — the dose definition (this Mac, no MATLAB)

`scripts/dose_parity_check.py` reads every recording through `fus.archive` and writes `results/online_dose/{parity,sensitivity,acquisition_settings}.csv` plus a short README holding the numbers. Figures, if any, are aggregate and need a person to look at them.

| Test | What | Criterion |
|---|---|---|
| **T0.1 parity** | the engine's final dose vs `extract(...).to_dict()["cum_2nd_harmonic_xlsx"]`, all recordings of Mice 2–24 (138 targets) and Mouse 1; for the 47 imaged sonicated targets also vs [`doses.csv`](../../results/histology/slices/doses.csv) (Mouse 1 T1 summed over its three recordings) | relative error ≤ 1e-9 |
| **T0.2 gain** | multiply every spectrum by 0.1, 1, 10 | dose unchanged, ≤ 1e-12 |
| **T0.3 `NMCavH2`** | port `ScopeTool_Decider.m:51–62` with `fdivider` and `Hcorrection` from the recording's own baseline bursts (`ScopeToolController.m:740–747`) and the template settings (`FreqRatios = [2 2 2.5 1.5]`, `W1 = 2000`); report each target's mean and sum of `nm_db` against its dose | none: a measured number for integration-spec §2 |
| **T0.4 baseline source** | recompute each target's dose with the baseline of the mouse's **first-fired** target (order from `data.niscope.tracktime`), as a session-level baseline would give | rule A3: median shift in log dose < 0.05, maximum < 0.15 |
| **T0.5 window** | ±381 Hz (training) vs ±900 Hz (`ControlTool.m`) and ±2000 Hz (`ScriptTemplate.m`) | none: shows why `NMbandH2` indices must not be reused |
| **T0.6 settings** | tabulate each recording's `data.niscope` sample rate, spectrum length, df, window/FFT type and receiver frequency, and the carrier, by mouse and day | the table exists; compared with a live session in A2 |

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
| `--baseline-source {target,session}` | the A3 effect in the GUI |
| `--inject-nans P` | a fraction `P` of bursts set to NaN: no crash, no NaN output, `n_skipped` shown |
| `--drop-bursts P` | removes a fraction `P` of bursts, as a `BusyMode 'drop'` overrun would: dose falls by about `P`, no crash |
| `--settings {ok,wrong-carrier,wrong-df}` | the "not validated" state, no prediction |
| `--event-demo` | loads a recording with `interlock == True` in [`results/acoustic_eda/recordings.csv`](../../results/acoustic_eda/recordings.csv) (36 of 145); marks its `wb_event` bursts and shows the end-of-run `goal_reduced` flag |
| `--headless --mouse 7 --dump-csv out.csv` | no GUI, for `pytest` |

---

## 6. Stage 2 — the production MATLAB code, no hardware

**Replay structs.** Two routes:

- **A (preferred, on a MATLAB machine with the original recordings):** adapt the lab's `ConvertOldScopeToolFiles.m`. It already splits an old recording into `NMPREs` (the first `DummyBursts`) and `NMs`, and derives `f`, `f_0`, `FreqShowij`, the bands, `fdivider` and `Hcorrection`, so it is the lab's own mapping. It is a script with four hard-coded `H:\DATA\Example ScopeTool Data\...` paths: parametrise the paths and change nothing else.
- **B (this Mac):** `scripts/export_replay_mat.py` writes `matlab/replay_data/replay_mouse07.mat` (and `08`) with `scipy.io.savemat`, holding only what the tool reads: `NMs` (the `FreqShowij` subset), `NMPREs`, `f`, `f_0`, `Sub_Sonication_Index`, `Burst_Number`, `NMVoltageHistory`, `T_in_Sonication`, `NUMWBevents`, `Cycle`, `DummyBursts`. The mapping is ours, not the lab's.

**Harness (`matlab/sim_replay_newscopetool.m`).** Declares the globals, loads a replay struct, and runs a MATLAB `timer` that copies one burst at a time into `parameters` and calls `DeliveryPredictorTool('Update')` at the `NAcquireBeforeUpdate` cadence. Supports Play, Pause and Speed, and closing and reopening the window mid-replay. Before and after every `Update` it snapshots `parameters`, `niscope` and `AWG` and asserts `isequal`.

**Parity (`matlab/verify_parity.m`).** Runs `dose_update.m` and `predict_delivery_core.m` over the 47 sonicated targets of Mice 1–8 for M3a and M2 and writes `matlab_parity_out.csv`. `tests/test_delivery_models_parity.py` compares it with the Python engine. Both sides read the same table and interpolate linearly in log dose, so the criteria are tight.

---

## 7. Stage 3 — `NewScopeTool` simulate mode on the lab PC

1. Copy `DeliveryPredictorTool.m`, `dose_update.m`, `predict_delivery_core.m` and `delivery_models.json` into `NewScopeTool/`.
2. The lab reviews and applies `matlab/hook.patch`, the one line from [integration-spec §1](integration-spec.md#1-how-newscopetool-runs-a-burst-and-where-the-hook-goes).
3. Start `NewScopeToolStart` in simulate mode. That mode is keyed to the computer name (`PHS011269`), so the lab adds a case for its PC or the run is on that machine.
4. Run a 6-target mock sonication, 120 bursts per target. Simulate-mode spectra are random noise, so this stage tests **wiring, timing and crash safety, not numbers**, except one: normalised ratios sit near 1, the dose stays near (5 + 120) / 10⁴ ≈ 0.012, and the range guard must fire.

---

## 8. Acceptance checklist (before any live animal)

| Stage | Test | Pass criterion |
|---|---|---|
| **0** | T0.1 parity, 138 targets plus Mouse 1 | relative error ≤ 1e-9 |
| **0** | T0.2 gain invariance | ≤ 1e-12 |
| **0** | T0.4 baseline source | rule A3 met, or the decision recorded in integration-spec §9 |
| **1** | table vs frozen [`predictions.csv`](../../burst_ml/results/external_m7_m8/predictions.csv) (M3a and M2, 12 targets, q05–q95) | every difference ≤ 0.5 percentage point (Monte-Carlo tolerance; the frozen quantiles come from 200,000 draws) |
| **1** | table rebuilt with a second seed | agrees with the first to ≤ 0.2 point |
| **1** | `--inject-nans 0.05`, `--drop-bursts 0.02`, `--settings wrong-carrier` | no crash, no NaN output, expected dose change, guard text shown |
| **1** | interactive check on Mice 7 and 8 (a person; agents here cannot see figures) | model switch is smooth, the range guard greys the numbers, bands and the wideband tick render |
| **2** | `verify_parity.m` on 47 targets × 2 models | dose relative error ≤ 1e-9; quantile absolute error ≤ 1e-9 |
| **2** | `isequal` of the globals across a full replay | always true |
| **2** | close and reopen mid-replay | the whole history up to `bigindex` is backfilled |
| **3** | 6-target mock run | hook time max and 99.9th percentile ≤ 5% of `Cycle`; bursts fired per target and tick spacing identical to a run without the hook; no errors on close; a corrupted `delivery_models.json` disables the tool and the sonication is unaffected; the range guard fires |
