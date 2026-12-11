# matlab/ — the delivery readout for NewScopeTool

The running 2nd-harmonic **dose** of the target being sonicated, and what a model says about GFP+ delivery *if the
sonication stopped now*, in two forms that read the same numbers. The default model is **BubbleBeat, exploratory**: dose
plus a level term and a sync term from the lab decider's harmonic and wideband levels, refit causally on Mice 1–8 and
tested only by leaving one mouse out (its terms are shown on a line of their own; the sync term is information, not
something to aim for). The dose-only M3a (the pre-registered primary) and M2, tested on Mice 7–8, are on the drop-down:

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
only); the decider also run around the lab's own `ScopeTool_Decider.m` on made-up spectra; and **run inside the lab's own
`NewScopeTool` controller on that Mac, with the scope, the AWGs and the motor emulated** (the trial, below). **Not run on
the lab PC (no run there is planned: dropped 2026-12-11), not reviewed by the lab. The dose stop has never run on a live system or an animal.** Nothing in this folder
edits the lab's code: the one-line hook is [`hook.patch`](hook.patch), for the lab to review, and the decider is a new
file that the lab selects by name.

## Files

| File | What |
|---|---|
| `DeliveryPredictorTool.m` | the pop-up: one `persistent` state, called as `DeliveryPredictorTool('Update')` by the hook; also opens the window |
| `ScopeTool_Decider_Dose.m` | the decider: calls the lab's decider (`parameters.NMDoseBaseDecider`, default `ScopeTool_Decider`), returns its voltage, adds the dose and prediction, optional dose stop. Call it with no arguments once before SONICATE to warm it up |
| `dose_update.m` | the dose engine: `s = dose_update('new')`, `s = dose_update('step', s, parameters, bigindex)`, `[d, n] = dose_update('dose', s, ssn)`, `[B, nb] = dose_update('baseline', s, ssn)`, `f0 = dose_update('f0', parameters)`. One baseline **per target**. A pure function of its arguments (no globals) |
| `predict_delivery_core.m` | `out = predict_delivery_core(models, 'M3a', dose [, dose_ref])`: interpolation in the exported table, nothing random |
| `bubble_update.m` | BubbleBeat's features: `F = bubble_update(parameters, bigindex, models.models.BubbleBeat)` reads `Sub_Sonication_Index`, `NMCavH2`, `NMCavWB`, `NMgoalsSSN` (or `NMHgoal`) and, for its settings check, `usebl`, `FreqRatios`, `ReceiverFreq`; recomputed from the columns on every call (no state). Python twin: `src/fus/bubble.py` |
| `predict_bubble_core.m` | `out = predict_bubble_core(models, 'BubbleBeat', dose, F.shift(j), F.in_range(j))`: η = β₀ + β₁·log(dose) + level + sync, looked up in the model's η table; its own dose range; `out_of_range` outside the features it was fit on |
| `delivery_guard.m` | `probs = delivery_guard(models, parameters, engine)`: why the models do not apply to this session (carrier, bin width, baseline bursts, interleaving). Shared |
| `delivery_text.m` | the readout's words: the number format, the band text, the "no number" reasons. Shared |
| `load_delivery_models.m` | reads `delivery_models.json` and refuses a file that breaks any rule in [`model-file.md`](../docs/newscopetool-integration/model-file.md) (schema 2, shapes, quantile order, a feature set it implements), with a message that names the cause; returns its SHA-256. Shared. `[m, msg, sha] = load_delivery_models('<file>')` checks a file by itself |
| `delivery_models.json` | **the model, frozen**: the predictive-quantile tables, the coefficients, the range and settings it was fit on, the test record, the limits text. No `.m` file holds a model number. Written by `scripts/export_delivery_models.py` (this project's) or `scripts/fit_delivery_model.py` (a retrain: [below](#retraining-the-model)); its SHA-256 is shown in the window and stored with the session |
| `export_training_rows.m` | **for a retrain:** `T = export_training_rows('<session>.mat', 'Mouse', 11, 'CSV', 'rows.csv')` writes one row per target, the dose and BubbleBeat's features as the readout showed them at its last burst, in the columns the fit reads. Read-only |
| `hook.patch` | the single added line for `ScopeToolController.m` |
| `sim_replay_newscopetool.m` | harness: declares the controller's globals, builds `parameters` the way the controller does, replays a saved session burst by burst through the hook, and optionally through a decider the way the controller calls it |
| `check_session_file.m` | **for the lab PC:** `check_session_file('<a session file NewScopeTool saved>')` says whether the readout's numbers can be trusted on it (acquisition settings against training's, linear amplitude spectra, the stored doses recomputed from the file); see "Check one saved session" below. Installed with the others |
| `verify_parity.m` | MATLAB vs the Python engine on all 49 recordings of Mice 1–8, both models |
| `check_real_decider.m` | runs the lab's own `ScopeTool_Decider.m`, plain and under ours, on made-up spectra; skipped when the lab's folder is not next to the project |
| `check_drop_in.m` | **a test of ours, not installed:** copies the installed files into a scratch folder with a given models file as `delivery_models.json`, replays Mouse 7 through the decider and the pop-up from there, and says whether the file works dropped in |
| `check_baselines.m` | per-target baselines over several SONICATE presses, a re-run, and mid-session recovery (called by `run_checks`) |
| `check_bubblebeat.m` | BubbleBeat's features and lookup against Python's at every burst of Mice 1–8, that a burst's features need nothing after it, and its settings check (called by `run_checks`) |
| `run_checks.m` | every check below in one call |
| `harness_only/` | test stand-ins that are **never installed**: `StubLabDecider.m` (a stand-in for the lab's decider); `shims/` (`nanmean`, `nansum`, `nanmax`, `nanstd`: the Statistics Toolbox functions the lab's controller and decider call; this MATLAB does not have them); `newscopetool_trial/` (the emulated scope, motor and toolbox functions, and the driver, for the trial; its README says what is emulated) |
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

Or copy the twelve files the installer lists (`DeliveryPredictorTool.m`, `ScopeTool_Decider_Dose.m`, `dose_update.m`,
`predict_delivery_core.m`, `bubble_update.m`, `predict_bubble_core.m`, `delivery_guard.m`, `delivery_text.m`,
`load_delivery_models.m`, `delivery_models.json`, `check_session_file.m`, `export_training_rows.m`) next to the controller and apply `hook.patch` by hand. The installer selects no decider: that is
the lines in a Controller Script below.

**MATLAB version.** The models file is read with `jsondecode` (R2016b or later). On an older MATLAB the readout says so
in one line and shows nothing; the sonication is unaffected. Without Java the file's SHA-256 reads `unavailable`.

## The decider

In the Controller Script, **after** the line that calls `ScopeToolController` (that call runs `Initialize`, which sets
`parameters.CONTROLLERNAME` back to the lab's decider), and before SONICATE:

```matlab
parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';
parameters.NMmaxDose      = inf;                 % the optional dose stop; inf = off (the default). Initialize leaves it alone
parameters.NMDoseF0       = AWG.AWG1.Frequency;  % only in the two-AWG scripts (2XD computer): see below
ScopeTool_Decider_Dose;                          % warm-up: loads the models and runs the code once, so burst 1 is not slow
```

**`NMDoseF0` (two-AWG scripts).** The lab's two-AWG Controller Scripts drive the AWGs at F and F + 31 Hz and set
`parameters.f_0` to their mean, F + 15.5 Hz. The training recordings stored F as `f_0` (their `Tracker.FreqRatios(1)`,
(2F + 31)/F, shows the same two tones). The dose window is centred on the bin nearest 2·`f_0`; with the mean, 2·`f_0` is
31 Hz higher than in training and the centre bin moves up by 2 bins. That moves the dose by a median 1.0% (at most 3.7%) and the M3a median by 0.19
points (at most 0.86; [`results/online_dose/README.md`](../results/online_dose/README.md), T0.5b). With
`NMDoseF0 = AWG.AWG1.Frequency` the window is where training had it, and the window's settings line says so. Left unset,
the readout uses `f_0`. In a one-AWG script `f_0` is already the carrier: leave it out.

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
| `NMDoseState` | 1×N: 0 no dose yet, 1 prediction ok, 2 dose below the models' range, 3 above it, 4 acquisition settings not validated for these models (for BubbleBeat also its own settings, and a target with no finite level after 10 bursts), 5 a BubbleBeat feature outside the range it was fit on |
| `NMDoseLevel`, `NMDoseSync` | 1×N: BubbleBeat's level and sync terms (logit) behind the burst's prediction; NaN while a term is off (no level until 10 bursts follow a target's first burst at the goal; no sync for a target's first 45 bursts) and under M3a or M2 |
| `NMDoseStopBurst` | 1×targets: the burst at which the dose stop ended the target (0: never) |
| `NMDoseBaseline`, `NMDoseBaselineN` | 1×targets: the zero-volt baseline each target's dose is divided by, and the number of bursts it was averaged over. Recorded when the target starts, because the controller clears `NMPREs` before every target; the pop-up rebuilds from them mid-session |
| `NMDoseStart` | 1×targets: the controller's `StartTime` of the firing the target's fields above (and `NMDoseStopBurst`, and the target's `NMDose` columns) were written for. The readout trusts those fields only while it equals `StartTime`: the controller's `Initialize` leaves them behind when it puts the lab's decider back, and an operator can change decider mid-session |
| `NMDoseInfo` | which decider, model, limit, models file (SHA-256) and window centre (`window_f0_hz`) produced the numbers |

A target's columns, stop burst and baseline are cleared on the decider's first call of a firing (the target's first burst, or
the first burst it sees if it was selected later), so a target that is run again carries no old values. Options, all read
from `parameters` on every burst and none has to exist: `NMmaxDose` (`inf`), `NMDoseModel` (unset: the file's first model, `'BubbleBeat'`; or `'M3a'`, `'M2'`),
`NMDosePrintEvery` (10; 0 prints nothing), `NMDoseBaseDecider` (`'ScopeTool_Decider'`), `NMDoseF0` (unset: `f_0`).

**The dose stop, `NMmaxDose`.** After the burst that brings the dose to the limit or above, the decider returns 0 V and
sets `status = 4`, which is how the controller's own `NMmaxHsum` and `NMmaxNgood` rules end a target; the controller
stops that target's timer at its next tick and **goes on to the next target of the press** (shown in the trial below:
six targets in one press, three of them ended by the limit).

- Only a positive finite number arms it. `Inf` and `NaN` mean off; zero, a negative number, text, a vector or a logical
  are refused with a message, because a zero limit would end every target at once.
- The burst that reaches the limit is delivered, so the dose can overshoot by one burst.
- It is not applied, and says so, while the settings guard fails, while there is no dose, and after an error in our part.
- It stops on **dose**, not on delivery. Dose goes with rank within a mouse, not with a mouse's overall level, and the
  90% band is about 62 points wide: a dose limit equalises dose between targets and cannot promise a GFP+ fraction.
- **It has run only on replayed sessions: through a stand-in for the controller, and inside the lab's controller on
  this Mac with emulated devices.** No evidence supports any particular limit, it has never run on the lab's PC or an
  animal, and the lab has not reviewed it. Do not arm it on an animal before they have.

**When it breaks.** An error in our part gives one warning and switches it off for the rest of the session; the voltage
stays the lab decider's. After fixing the cause, `clear ScopeTool_Decider_Dose` re-arms it. `NewScopeToolStart` runs
`warning off` for the whole session, so with warnings off the message is printed on the command window in red instead
(`lastwarn` still names it). An error inside the lab's
decider is not caught here, as before. (The lab's decider calls `nanmean` and `nansum`, so it needs the Statistics
Toolbox; ours does not.)

## Use of the pop-up

| Call | Does |
|---|---|
| `DeliveryPredictorTool('Open')` | opens the window (the engine runs from the hook whether or not it is open; reopening backfills the history) |
| `DeliveryPredictorTool('Close')` | closes it; the session is kept |
| `DeliveryPredictorTool('SetModel', 'M2')` | switch model (also the drop-down; the default is the file's first, `'BubbleBeat'`) |
| `DeliveryPredictorTool('SetReference', ssn)` | relative readout against a finished target (M3a only; `0` turns it off); also the window's "Reference" menu |
| `DeliveryPredictorTool('Export', 'file.csv')` | one row per burst, with the models file's hash. The button writes `delivery_readout_<time>.csv` in `parameters.workingdirectory` if that folder exists, else the current folder; no dialog (a dialog would block the timer). The status line names the file |
| `DeliveryPredictorTool('Reset')` | forget the session; it is rebuilt at the next burst from the columns and, with the dose decider selected, the baselines it recorded (see below) |
| `DeliveryPredictorTool('Disable')` / `('Enable')` | make the hook a no-op / back on |

Any error inside the tool disables it with a message in the window; the hook's `try … catch` is the second layer. The
window's controller row names the active decider and says whether a dose stop is armed ("dose stop ARMED at 1.50"), or
that a limit is set but not active because another decider is selected. The session table scrolls (a list box) and tags a
target the dose stop ended ("dose stop at burst 44").

## What to know before relying on it

- **Baselines are per target.** `NewScopeTool` zeroes the zero-volt bursts (`NMPREs`) before every target and records
  new ones (`getDummys`) only before the first target of each SONICATE press (`ScopeToolController.m`, read, and run in
  the trial). The models were fit with each target's *own* first five bursts. The engine fixes each target's baseline when
  that target starts: its own press's zero-volt bursts. With one target per press that is the training definition; with
  several targets in one press, targets 2 onward use the press's baseline (the first target's), which across the saved
  recordings moved the dose by a median 0.065 and at most 0.23 in log units
  ([`results/online_dose/README.md`](../results/online_dose/README.md), T0.4): through the M3a median about 1 point of
  GFP+ (at most 6) against a 90% band about 62 points wide. A target fired again takes the baseline current then and
  leaves the others alone. The info panel says so. **Whether the lab fires one target per press is a question for them.**
- **Select the dose decider before the session starts.** It records each target's baseline (`NMDoseBaseline`) when the
  target starts, so a pop-up opened or reset later, or a decider re-armed by `clear`, rebuilds every dose exactly. A
  pop-up with no dose decider behind it that misses a press's first target shows no dose for that press's targets
  (never a wrong one) and the right one from the next press on.
- **Fields of an earlier firing are ignored.** `ScopeToolController('Initialize')` sets `CONTROLLERNAME` back to the lab's
  decider (line 29) and `init_sonication_data` empties the controller's own arrays but not the decider's `NMDose*` fields;
  an operator can also switch deciders mid-session. A record written for an earlier firing would then be applied to a new
  one (the trial found it: with the window trusting every record, doses after a re-initialise were off by a factor of the
  baseline ratio). So the decider stamps each target's fields with that firing's `StartTime` (`NMDoseStart`), and the
  window, the decider and `check_session_file` use a record, a stop burst or a stored dose only when the stamp matches. A
  target without a current record takes the latest zero-volt bursts or, if there are none, shows no dose. A session file
  stored before the stamp existed, or one with no `StartTime`, is trusted as before.
- **`NMCavH2` is not dose** and is never used (spec §2). The dose window is ±20 bins around 2·f₀ (±381 Hz); the
  controller's own bands are wider.
- **The settings guard.** No prediction unless the carrier is within 1% of 837 kHz, the bin width within 1% of 19.07 Hz,
  at least 3 baseline bursts exist and there are no interleaved low bursts. **The lab's current Controller Scripts do not
  pass it:** `ScriptTemplate_H3.m` is at 837 kHz but samples at 6.25 MHz × 187,500 points (23.84 Hz bins), so the window
  shows no number until the scope is set to what the training recordings had (5 MHz × 150,000 samples, `ffttype` 2,
  `fftaddwindow` 1, 5 zero-volt bursts; `niscope.SampleTime` stays at 30 ms). The template script's carrier and bin width
  (0.2743 MHz, 33.3 Hz) are further off. The guard does not read `niscope`; the tool reads only `parameters`.
- **Is the live spectrum the training spectrum?** The scale is: the stored training spectra equal what the PicoScope code
  of `NewScopeTool` computes from the stored waveforms, to 1e-13 or better in the 2nd-harmonic window, on four recordings
  ([`training_fft_check.csv`](../results/online_dose/training_fft_check.csv)), and `ScopeToolDefaults.m` sets
  `niscope.ffttype = 2` (linear) with no Controller Script changing it. A dB or phase spectrum would still need someone to
  set it; the engine then sees negative window sums and says so. What the lab PC is *actually* set to is in no file here:
  **check one session file it saved** (next section).
- **"If stopped now"** is an extrapolation: the models were fit on end-of-target doses. The band does not narrow as
  bursts accumulate.
- Doses outside 0.34–3.33 show no number.

## Check one saved session (on the lab PC, 30 seconds)

```matlab
check_session_file('<full path of a session file the controller saved>.mat')      % any file its Save wrote
```

It reads `curparameters` and `curniscope` and prints whether the scope, sample rate, record length, `ffttype` and
`fftaddwindow` are the training ones, whether the spectra are linear amplitudes (no negative values), whether the bin
width and carrier pass the guard, and, if the session ran under `ScopeTool_Decider_Dose`, whether the doses recomputed
from the file equal the stored `NMDose`. The verdict is one of: `spectra and settings as in training`; `acquisition
differs from the training one`; `NOT a linear amplitude spectrum`; `the stored doses differ`. It changes nothing and
returns the same report as a struct. A file that holds only one location's bursts (a save from a single target) is
recognised and said so.

## Retraining the model

The model is data. Every number a model decides is in `delivery_models.json`; the `.m` files hold none. So a retrained model
is **dropped in**: put the new file next to the `.m` files as `delivery_models.json` (keep the old one under another name) and
start the readout. The console prints `Dose readout ready: models <date> (sha256 <12 characters>)`, the window shows the same
characters, and the decider stores the full SHA-256 with every session. A file the loader finds wrong is refused whole, with the
cause, and the window shows nothing; the sonication is unaffected. A file may hold any of BubbleBeat, M3a and M2; the first is
the default.

To refit BubbleBeat from the lab's own sessions and histology (the whole procedure, the columns, what a refit keeps and what it
cannot do: [`model-file.md`](../docs/newscopetool-integration/model-file.md)):

```matlab
T = export_training_rows('<a session file>.mat', 'Mouse', 11, 'CSV', 'rows_mouse11.csv');   % per target: dose, level and sync features
```

```bash
# add k and n (GFP+ cells, cells counted) to those rows, drop the ones marked valid = 0, append them to a copy of
# data/delivery_training_targets.csv (the 47 targets the shipped model was fit on), then:
python scripts/fit_delivery_model.py --table my_table.csv --base matlab/delivery_models.json --out new_models.json
```

It needs numpy, scipy and pandas and nothing else of this project's: no acoustic zip, no histology. It checks the table, refits
BubbleBeat, carries M3a, M2 and the dose definition over from `--base`, checks the new file against the loader's rules and,
where MATLAB is found, with `load_delivery_models` itself, and prints the leave-one-mouse-out record, the model's only test.
The feature definition (`feature_set`: `bubble_update.m` and its constants) is not refit: a different one is new MATLAB code.

## The trial: the lab's controller on this Mac, devices emulated

```bash
.venv/bin/python scripts/export_replay_mat.py        # once
.venv/bin/python scripts/newscopetool_trial.py       # ~1.5 min: copies NewScopeTool/, installs the readout, runs MATLAB
```

It copies the lab's folder (the original is never edited), installs the readout into the copy, and runs `NewScopeToolStart`,
a Controller Script, the SONICATE button's code, `getDummys`, the per-target timer, `sonication_data`, our decider,
the hook, the pop-up and SaveAll as the lab wrote them. Only the devices are stand-ins (the PicoScope read serves one recorded
session, Mouse 7; the motor answers "ready"; the AWG text goes to files), set up as the 2XD computer's two-AWG system.
[`matlab/harness_only/newscopetool_trial/README.md`](harness_only/newscopetool_trial/README.md) lists every stand-in and every
change to the copy. Result: [`results/online_dose/newscopetool_trial.json`](../results/online_dose/newscopetool_trial.json).

- **A. Six SONICATE presses, one target each,** each press's zero-volt bursts scaled differently: the stored doses equal
  the formula on the controller's own columns to 5e-16, target 1 equals Python's replayed dose at every burst (3e-16), the
  pop-up equals the decider exactly, and the recorded baselines equal the ones used (3e-16).
- **B. One press over all six targets, dose stop at 0.437:** targets 1, 3 and 5 ended at bursts 44, 26 and 27, the first
  burst at or above the limit, and after each the controller went on to the next target; targets 2, 4 and 6 ran to burst
  52. So `status = 4` ends the target, not the press. Stored doses against Python's: 5e-16.
- **SaveAll** wrote the session file, and `check_session_file` on it says "spectra and settings as in training".
- No burst was dropped (1,051 served = 55 zero-volt + 996 sonicating, none beyond what was armed); the pop-up's `Update` took a
  median 0.14 ms and at most 25 ms in the committed run (maxima of 13, 22 and 25 ms in the last three committed runs; window
  open, headless, `Cycle` 0.05 s, so 2.5% of the lab's 1 s at worst).

**What it cannot show:** the PicoScope and AWG drivers, a real FFT and real timing on Windows and the lab's MATLAB
release, the lab's own settings (the trial's script is the lab's `ScriptTemplate_H3.m` with the training acquisition and a
shorter cycle), a person looking at the window. A run on the lab PC would show the first two (none is planned: dropped 2026-12-11); the 30-second check above reads the settings from one saved file; the window needs a person.

**Things the trial turned up in the lab's code on R2026b** (not changed here; for the lab):
`NewScopeToolStart` runs `warning off` for the session; `for a=1:size(X);` with a matrix argument is a vector colon
operand, which R2026b rejects (7 places: `ControlTool.m`, `MoveToImager.m`, `ScopeToolCallback.m`, `PosTool.m`,
`Helper Functions/simagescC.m`); SaveAll writes the file and then its screenshot `print` fails on a figure with UI controls;
the controller and decider call `nanmean`, `nansum`, `nanmax` and `nanstd` (Statistics Toolbox); with one AWG
(`AWG.TWOAWG = 0`) `sonication_data` reaches `error('NATHAN NEEDS TO CODE THIS')` (as read; the 2XD computer is the
two-AWG one); `NBurstsForSonication` is fixed when the script runs (the controller sizes its arrays with it), so it
cannot be changed between presses; "niScope simulate" has only Windows `.mexw64` files and an older read function, so it
cannot acquire anywhere else; each saved file of 6 × 52 bursts is about 223 MB.

## Checks

```bash
.venv/bin/python scripts/export_replay_mat.py          # once: matlab/replay_data/*.mat (reads the zip; git-ignored)
/Applications/MATLAB_R2026b.app/bin/matlab -batch "cd matlab; run_checks"     # about 30 s
```

`run_checks` writes [`results/online_dose/matlab_checks.json`](../results/online_dose/matlab_checks.json) (every
check, the models file's SHA-256) and `matlab_parity_out.csv`, and raises an error if a check fails;
`tests/test_delivery_models_parity.py` compares both with the Python engine without needing MATLAB, and fails if
`delivery_models.json` changed after the last run (it does the same for `newscopetool_trial.json`).
`FUS_TEST_MATLAB=1 .venv/bin/python -m pytest tests/test_matlab_readout.py` runs the MATLAB side from pytest.
`check_real_decider.m` is part of `run_checks`; it needs the lab's `NewScopeTool/` folder next to the project and is skipped
without it.

The 51 checks cover: dose and quantiles equal Python's on 49 recordings of Mice 1–8 (to 1e-9); `parameters`, `niscope`,
`AWG` and `graphics` identical (`isequaln`) before and after every call over full replays with the window open; `gcf`/`gca`
unchanged; a hook called only every 7th burst; the window closed at burst 300 and reopened at 500; a replay driven by a
`BusyMode 'drop'` timer; NaN bursts, dropped bursts and a wrong carrier; a corrupted and an inconsistent models file;
hook time against the 1 s cycle (this Mac, hidden window); and, for the decider: the same voltage as the lab's decider on
every burst of Mice 7 and 8 with no `parameters` field changed but its own `NMDose*`; its stored dose equal to Python's at
every burst; agreement with the pop-up; the dose stop at limit 1.0, bad limits, a wrong carrier with a limit set, and an
error inside our stage; the warm-up and the cold start; its call time; the lab's own `ScopeTool_Decider.m` underneath it
on made-up spectra; the switch-off message with every warning off; per-target baselines over several presses and a re-run
(`check_baselines.m`); recovery after a `Reset` and a `clear`; the window centre with and without `NMDoseF0`; `check_session_file` on a good file, a dB file, a file with
no records and a file with the lab's 6.25 MHz settings; for BubbleBeat, features and quantiles equal to Python's at
every burst of Mice 1–8 (`check_bubblebeat.m`), the decider with it as the default (same voltage, its stored terms, states
and quantiles equal to Python's at every burst of Mice 7 and 8), NaN bursts through the decider and the pop-up, the pop-up
with it (globals unchanged, its terms line) and its hook time; for a retrain, `export_training_rows` on saved Mice 7–8
sessions (the readout's dose and the training table's features), the loader's refusals with the cause named, and a models
file without M3a dropped in next to scratch copies of the readout's files (`check_drop_in.m`); Code Analyzer syntax errors.
Python's side: `.venv/bin/python -m pytest tests -q` (274 tests; 5 of them run MATLAB and need `FUS_TEST_MATLAB=1`, among them
the loader's verdict on 45 model files against Python's validator, a saved session exported in MATLAB and refit in Python,
and a retrained file dropped in).

What this cannot show, and only a run on the lab PC could (none is planned: dropped 2026-12-11): the PicoScope and AWG drivers and a real FFT, the controller's
graphics load and timer behaviour on Windows, that a decider chosen by name survives the controller's own
re-initialising (read, never run), the lab's MATLAB version and toolboxes, what the live acquisition is set to
(`check_session_file` answers that from one saved file), and a person looking at the window. The lab's own decider has
been run on made-up spectra and, in the trial, on one recorded session's spectra with emulated devices.
