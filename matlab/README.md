# matlab/ — the delivery readout for NewScopeTool

The running 2nd-harmonic **dose** of the target being sonicated, and what the two dose-only models (M3a, M2) say about
GFP+ delivery *if the sonication stopped now*, in two forms that read the same numbers:

- **a pop-up window**, `DeliveryPredictorTool`: read-only, called by one added line in the controller;
- **a decider**, `ScopeTool_Decider_Dose`: the controller calls whatever function `parameters.CONTROLLERNAME` names on
  every burst. This one runs the lab's `ScopeTool_Decider` first and returns its voltage unchanged, then stores the dose
  and the prediction with the session's data and prints them. It also has a **dose stop that is off unless you set a
  number** (below).

The lab asked for the work to be built into the decider function, and describes `NewScopeTool` as an updated version of
older software that is still in beta, so expect bugs on either side. Design, hazards and what the numbers can and cannot
say: [`integration-spec.md`](../docs/newscopetool-integration/integration-spec.md). Replay and tests:
[`local-simulation-spec.md`](../docs/newscopetool-integration/local-simulation-spec.md).

**Status.** Written and checked on replayed sessions of Mice 1–8, in MATLAB R2026b on the author's Mac (base product
only), and the decider also run around the lab's own `ScopeTool_Decider.m` on made-up spectra. **Not yet run inside
`NewScopeTool`, not run on the lab PC, not reviewed by the lab. The dose stop has never run on a live system.** Nothing in
this folder edits the lab's code: the one-line hook is [`hook.patch`](hook.patch), for the lab to review, and the decider
is a new file that the lab selects by name.

## Files

| File | What |
|---|---|
| `DeliveryPredictorTool.m` | the pop-up: one `persistent` state, called as `DeliveryPredictorTool('Update')` by the hook; also opens the window |
| `ScopeTool_Decider_Dose.m` | the decider: calls the lab's decider (`parameters.NMDoseBaseDecider`, default `ScopeTool_Decider`), returns its voltage, adds the dose and prediction, optional dose stop. Call it with no arguments once before SONICATE to warm it up |
| `dose_update.m` | the dose engine: `s = dose_update('new')`, `s = dose_update('step', s, parameters, bigindex)`, `[d, n] = dose_update('dose', s, ssn)`. A pure function of its arguments (no globals) |
| `predict_delivery_core.m` | `out = predict_delivery_core(models, 'M3a', dose [, dose_ref])`: interpolation in the exported table, nothing random |
| `delivery_guard.m` | `probs = delivery_guard(models, parameters, engine)`: why the models do not apply to this session (carrier, bin width, baseline bursts, interleaving). Shared |
| `delivery_text.m` | the readout's words: the number format, the band text, the "no number" reasons. Shared |
| `load_delivery_models.m` | reads and validates `delivery_models.json` (version, quantile order, SHA-256). Shared |
| `delivery_models.json` | the predictive-quantile tables, the range and settings it was fit on, the test record. Written by `scripts/export_delivery_models.py`; its SHA-256 is shown in the window and stored with the session |
| `hook.patch` | the single added line for `ScopeToolController.m` |
| `sim_replay_newscopetool.m` | harness: declares the controller's globals, builds `parameters` the way the controller does, replays a saved session burst by burst through the hook, and optionally through a decider the way the controller calls it |
| `verify_parity.m` | MATLAB vs the Python engine on all 49 recordings of Mice 1–8, both models |
| `check_real_decider.m` | runs the lab's own `ScopeTool_Decider.m`, plain and under ours, on made-up spectra; skipped when the lab's folder is not next to the project |
| `run_checks.m` | every check below in one call |
| `harness_only/` | test stand-ins that are **never installed**: `StubLabDecider.m` (a stand-in for the lab's decider) and `shims/nanmean.m`, `shims/nansum.m` (the Statistics Toolbox functions the lab's decider calls; this MATLAB does not have them) |
| `replay_data/` | git-ignored `.mat` replays; `scripts/export_replay_mat.py` writes them from `data/acoustic/US_Data.zip` |

## The hook

One line, inside the live-plot block of the burst loop (`ScopeToolController.m`, after
`ScopeToolController('Update Live Spectra'); drawnow limitrate;`):

```matlab
try DeliveryPredictorTool('Update'); catch; end
```

It runs every `niscope.NAcquireBeforeUpdate` bursts. The tool recomputes from `parameters.NMs`, so a skipped call loses
nothing. The spelling adds no message to MATLAB's Code Analyzer for the controller (260 before and after, R2026b).

From the project root, on a **scratch copy** (nothing in `NewScopeTool/` changes):

```bash
.venv/bin/python scripts/install_newscopetool_readout.py --scratch --apply
```

On the lab's copy, after the lab has reviewed [`hook.patch`](hook.patch) (the installer keeps the CRLF line endings, writes
`ScopeToolController.m.before_readout`, and `--revert` restores the controller byte for byte):

```bash
.venv/bin/python scripts/install_newscopetool_readout.py --target <path to NewScopeTool> --apply
.venv/bin/python scripts/install_newscopetool_readout.py --target <path to NewScopeTool> --revert
```

Or copy the eight files the installer lists (`DeliveryPredictorTool.m`, `ScopeTool_Decider_Dose.m`, `dose_update.m`,
`predict_delivery_core.m`, `delivery_guard.m`, `delivery_text.m`, `load_delivery_models.m`, `delivery_models.json`) next
to the controller and apply `hook.patch` by hand. The installer selects no decider: that is two lines in a Controller Script.

## The decider

In the Controller Script, **after** the line that calls `ScopeToolController` (that call runs `Initialize`, which sets
`parameters.CONTROLLERNAME` back to the lab's decider), and before SONICATE:

```matlab
parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';
parameters.NMmaxDose      = inf;      % the optional dose stop; inf = off (the default). Initialize leaves it alone
ScopeTool_Decider_Dose;               % warm-up: loads the models and runs the code once, so burst 1 is not slow
```

Back to the lab's decider at any time, also mid-session: `parameters.CONTROLLERNAME = 'ScopeTool_Decider';`. Pressing
SONICATE after the number of targets changed makes the controller initialise again (after its "Data will cleared" dialog),
which sets the lab's decider back: select ours again. The pop-up's controller row says which decider is active.

**What it does.** Every burst it calls the lab's decider and returns that voltage. From the spectra the controller has just
stored it works out the target's dose so far, looks up "if stopped now", writes both into `parameters` and prints a line
every 10th burst, for example (a replayed session):

```text
Dose  SSN 1 burst 40: 0.40 | if stopped now: 7.2% GFP+  (50%: 1.8-17%, 90%: 0.0-40%)
```

| Stored in `parameters` (N = targets × `NBurstsForSonication`, the controller's own layout) | |
|---|---|
| `NMDose` | 1×N: the burst's target's dose after this burst (NaN until there is one) |
| `NMDeliveryQ` | 5×N: q05, q25, q50, q75, q95 of the predicted GFP+ fraction (NaN unless the state is 1) |
| `NMDoseState` | 1×N: 0 no dose yet, 1 prediction ok, 2 dose below the models' range, 3 above it, 4 acquisition settings not validated for these models |
| `NMDoseStopBurst` | 1×targets: the burst at which the dose stop ended the target (0: never) |
| `NMDoseInfo` | which decider, model, limit and models file (SHA-256) produced the numbers |

A target's columns are cleared at its first burst, so a target that is run again carries no old values. Options, all read
from `parameters` on every burst and none has to exist: `NMmaxDose` (`inf`), `NMDoseModel` (`'M3a'`, or `'M2'`),
`NMDosePrintEvery` (10; 0 prints nothing), `NMDoseBaseDecider` (`'ScopeTool_Decider'`).

**The dose stop, `NMmaxDose`.** After the burst that brings the dose to the limit or above, the decider returns 0 V and
sets `status = 4`, which is how the controller's own `NMmaxHsum` and `NMmaxNgood` rules end a target; the controller
stops that target's timer at its next tick.

- Only a positive finite number arms it. `Inf` and `NaN` mean off; zero, a negative number, text, a vector or a logical
  are refused with a message, because a zero limit would end every target at once.
- The burst that reaches the limit is delivered, so the dose can overshoot by one burst.
- It is not applied, and says so, while the settings guard fails, while there is no dose, and after an error in our part.
- It stops on **dose**, not on delivery. Dose goes with rank within a mouse, not with a mouse's overall level, and the
  90% band is about 62 points wide: a dose limit equalises dose between targets and cannot promise a GFP+ fraction.
- **It has been replayed against saved sessions only.** No evidence supports any particular limit, it has never run on a
  live system, and the lab has not reviewed it. Do not arm it on an animal before they have.

**When it breaks.** An error in our part gives one warning and switches it off for the rest of the session; the voltage
stays the lab decider's. After fixing the cause, `clear ScopeTool_Decider_Dose` re-arms it. An error inside the lab's
decider is not caught here, as before. (The lab's decider calls `nanmean` and `nansum`, so it needs the Statistics
Toolbox; ours does not.)

## Use of the pop-up

| Call | Does |
|---|---|
| `DeliveryPredictorTool('Open')` | opens the window (the engine runs from the hook whether or not it is open; reopening backfills the history) |
| `DeliveryPredictorTool('Close')` | closes it; the session is kept |
| `DeliveryPredictorTool('SetModel', 'M2')` | switch model (also the drop-down) |
| `DeliveryPredictorTool('SetReference', ssn)` | relative readout against a finished target (M3a only; `0` turns it off) |
| `DeliveryPredictorTool('Export', 'file.csv')` | one row per burst, with the models file's hash. The button writes `delivery_readout_<time>.csv` in the current folder; no dialog (a dialog would block the timer) |
| `DeliveryPredictorTool('Reset')` | forget the session. **Only between sessions** (see below) |
| `DeliveryPredictorTool('Disable')` / `('Enable')` | make the hook a no-op / back on |

Any error inside the tool disables it with a message in the window; the hook's `try … catch` is the second layer. The
window's controller row names the active decider and says whether a dose stop is armed ("dose stop ARMED at 1.50"), or
that a limit is set but not active because another decider is selected.

## What to know before relying on it

- **Install before the session starts.** `NewScopeTool` records the zero-volt bursts (`NMPREs`) once, for the first
  target, and zeroes them again before every later one. The pop-up and the decider take their baseline from them, so one
  that was not being called during the first target (hook added mid-session, `Reset` after it, the decider selected after
  it) shows *no dose* until the next run's baseline. The window says so.
- **One baseline per session.** The models were fit with each target's *own* first five bursts as baseline. Across
  the saved recordings the session baseline moved the dose by a median 0.065 and at most 0.23 in log units
  ([`results/online_dose/README.md`](../results/online_dose/README.md), T0.4). Through the M3a median that is about 1
  point of GFP+ (at most 6) against a 90% band about 62 points wide. The info panel says so.
- **`NMCavH2` is not dose** and is never used (spec §2). The dose window is ±20 bins around 2·f₀ (±381 Hz); the
  controller's own bands are wider.
- **The settings guard.** No prediction unless the carrier is within 1% of 837 kHz, the bin width within 1% of 19.07 Hz,
  at least 3 baseline bursts exist and there are no interleaved low bursts. The live FFT scaling, window and receiver
  must be compared with the recordings' by someone who can see a live session (spec A2). The template Controller Script
  uses a different carrier and bin width (0.2743 MHz, 33.3 Hz), for which the guard shows no number.
- **"If stopped now"** is an extrapolation: the models were fit on end-of-target doses. The band does not narrow as
  bursts accumulate.
- Doses outside 0.34–3.33 show no number.

## Checks

```bash
.venv/bin/python scripts/export_replay_mat.py          # once: matlab/replay_data/*.mat (reads the zip; git-ignored)
/Applications/MATLAB_R2026b.app/bin/matlab -batch "cd matlab; run_checks"     # about 20 s
```

`run_checks` writes [`results/online_dose/matlab_checks.json`](../results/online_dose/matlab_checks.json) (every
check, the models file's SHA-256) and `matlab_parity_out.csv`, and raises an error if a check fails;
`tests/test_delivery_models_parity.py` compares both with the Python engine without needing MATLAB, and fails if
`delivery_models.json` changed after the last run. `FUS_TEST_MATLAB=1 .venv/bin/python -m pytest tests/test_matlab_readout.py`
runs the MATLAB side from pytest. `check_real_decider.m` is part of `run_checks`; it needs the lab's `NewScopeTool/`
folder next to the project and is skipped without it.

The 33 checks cover: dose and quantiles equal Python's on 49 recordings of Mice 1–8 (to 1e-9); `parameters`, `niscope`,
`AWG` and `graphics` identical (`isequaln`) before and after every call over full replays with the window open; `gcf`/`gca`
unchanged; a hook called only every 7th burst; the window closed at burst 300 and reopened at 500; a replay driven by a
`BusyMode 'drop'` timer; NaN bursts, dropped bursts and a wrong carrier; a corrupted and an inconsistent models file;
hook time against the 1 s cycle (this Mac, hidden window); and, for the decider: the same voltage as the lab's decider on
every burst of Mice 7 and 8 with no `parameters` field changed but its own `NMDose*`; its stored dose equal to Python's at
every burst; agreement with the pop-up; the dose stop at limit 1.0, bad limits, a wrong carrier with a limit set, and an
error inside our stage; the warm-up and the cold start; its call time; the lab's own `ScopeTool_Decider.m` underneath it
on made-up spectra; Code Analyzer syntax errors.

What this cannot show, and only a run on the lab PC can: the real controller's graphics load and timer behaviour, that the
controller really ends a target on `status = 4` from a decider (read, emulated, never run), that a decider chosen by name
survives the controller's own re-initialising, Windows, the live acquisition's FFT scaling (A2), and the lab's MATLAB
version (`jsondecode` needs R2016b or later). The lab's own decider has been run only on made-up spectra.
