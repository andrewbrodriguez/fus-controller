# Response to the implementation review

> **Date:** 2026-12-10. **Answers:** [`implementation-review.md`](implementation-review.md) (reviewed 2026-12-09, committed as `critiques`). **How it was answered:** every point was checked against the code it names, and the points about the controller were then run in the lab's own `NewScopeTool` on this Mac with the scope, AWGs and motor emulated ([integration-spec](integration-spec.md) Stage 2b, [`newscopetool_trial.json`](../../results/online_dose/newscopetool_trial.json)). Nothing here has run on the lab PC, and the lab has not reviewed any of it.

## Verdicts

| Point | Verdict | What was done |
|---|---|---|
| **2A** `status = 4` may stop the whole press | **Wrong** | Nothing to fix. Run in the controller: the target ends, the press goes on |
| **2B** one baseline per session; `reset_` on a new `NMPREs` | **Right, and worse than stated** | Baselines are per target, fixed when the target starts |
| **2C** mid-session recovery | **Right** | The decider records each target's baseline; the pop-up rebuilds from the records |
| **2D** A2: is the live `NMs` linear amplitude? | **Right; the main risk. Partly settled** | Training scale shown; a one-file check written for the lab PC; two further findings (below) |
| **2E** older MATLAB | **Right, small** | One clear line on a MATLAB without `jsondecode`; the hash falls back to `unavailable` |
| **3.1** reference-target menu | Done | A menu in the window |
| **3.2** scrollable table | Done | A list box |
| **3.3** export folder | Done | `parameters.workingdirectory` if it exists |
| **3.4** stop tag in the table | Done | "dose stop at burst N" |
| **3.5** one-file A2 check | Done, in MATLAB | `matlab/check_session_file.m` |
| **3.6** 8-mouse model export | **Declined for now** | Needs a decision that is not mine (below) |
| **3.7** exploratory models stay out | Agreed at v5; **reversed 2026-12-10** | The project made BubbleBeat, refit causally, the default (integration-spec v6 §4): badged exploratory, its terms on a line of their own, no effect on the voltage or the dose stop. BubbleGPS stays out |

The review's strengths section (§1) matches what is committed; its figures are the ones in `matlab_checks.json` and `summary.json` as they stood (the timings move a little each run; there were 38 checks and 167 Python tests when this was written, and 48 and 195 since BubbleBeat was added).

## 2A. `status = 4` and a multi-target press: wrong

The review read `status = 4` as stopping the whole sonication timer. In `ScopeToolController.m`, `start_stop` loops over the selected targets. For each one it sets `bigindex` (line 299), `status = 1` (361), stamps `StartTime(current_SSN)` (387), starts a fresh timer and waits for it (388–389). `sonication_data` runs a burst only while `status` is 0 to 3 (423); with `status = 4` its next tick takes the `else` branch (639–642) and stops *that target's* timer, `wait` returns and the loop moves on.

I ran it rather than rely on the reading. One SONICATE press over all six targets of the trial session, `NMmaxDose` set to 0.437 (between the targets' doses at burst 52): targets 1, 3 and 5 ended at bursts 44, 26 and 27, the first burst at or above the limit, with 0 V, and after each the controller went on to the next target; targets 2, 4 and 6 ran to burst 52. Last bursts `[44 52 26 52 27 52]`, `NMDoseStopBurst` `[44 0 26 0 27 0]`: both equal what the stored doses predict. The pop-up and the decider agree to the last digit, and the stored doses equal Python's to 5e-16.

So the review's advice to verify before arming in a multi-target session is met for the controller's control flow; the dose stop is still off by default, has no animal evidence behind any limit, and has not run on the lab PC.

## 2B. One baseline per session: right, and the old engine was worse than the review said

The review is right that `getDummys` does not run before every target and that `NMPREs` is zeroed before each (`init_current_sonication_data`, line 881), and right that the committed engine reset itself when a new `NMPREs` appeared (`dose_update.m` lines 109–110 at the commit). It was worse than "wipe": the reset made the engine rebuild from column 1 with the **new** baseline, so a second press silently changed the first target's dose.

One correction to the review's premise: `getDummys` runs for the first target of each SONICATE press (`a == 1`, line 342), not once per session. With one target per press every target has its own zero-volt bursts, as in training. With several targets in a press, targets 2 onward share the press's.

Now: the engine fixes each target's baseline when that target starts, using the one the decider recorded for it, else the latest `NMPREs` it has seen. A later `NMPREs` applies to targets that start after it and never changes one that has started. A target fired again takes the baseline current then. One more case came out of the trial: recorded spectra replayed into a new session are identical to the last session's, which the engine mistook for the same firing; it now also compares `parameters.StartTime`, which the controller sets as a target's timer starts. Python and MATLAB have the same rules.

Evidence: `matlab/check_baselines.m` (two presses and a re-run, at every burst the stored dose equals the formula with the target's own press's baseline); Python tests in `tests/test_online_dose.py`; and in the controller, six presses with six different baselines: stored doses equal the formula to 5e-16.

What stays open (the lab's to say): whether the experiment fires one target per press. If it does, [A3](integration-spec.md#9-assumptions-and-open-questions) (a shared baseline moves the dose by a median 0.065 in log, at most 0.23; rule not met) does not arise.

## 2C. Mid-session recovery: right

The review's fix is in. `ScopeTool_Decider_Dose` writes `parameters.NMDoseBaseline` and `NMDoseBaselineN` for each target when it starts (saved with the session), and the engine takes a target's baseline from them when `NMPREs` is gone. `Reset` in the pop-up, or `clear ScopeTool_Decider_Dose`, in target 5 of a five-target, two-press run gives back every dose (`check_baselines.m`). Without the dose decider behind it, a `Reset` leaves no dose for targets of earlier presses, never a wrong one. The records in the trial equal the baselines used to 3e-16. They are stamped with the firing they were written for (`NMDoseStart` = the controller's `StartTime` for that target), because a record can outlive its firing (below).

## 2D. Is the live `NMs` linear amplitude? Right; partly settled

This is the point that can hurt: a wrong scale would pass the carrier and bin-width guard. What can be settled without the lab PC is:

- **The scale of what `NewScopeTool` computes for this scope.** The recordings' stored spectra equal the formula in `Devices/PicoScope3403Dn/MyniScopeReadFFTnew.m` (periodic Hann window, FFT of 2^18 points, divided by the record length, times √2, `abs` for `ffttype` 2) applied to their stored waveforms: four recordings, 576 bursts, at most 8e-14 relative in the 2nd-harmonic window ([`training_fft_check.csv`](../../results/online_dose/training_fft_check.csv)). `ScopeToolDefaults.m` sets `niscope.ffttype = 2` and no Controller Script changes it.
- **A dB or phase spectrum**, which someone would have to set, makes the window sums negative; the engine says so. The live guard does not read `niscope`: a source test keeps the tool to `parameters` only, and I kept that rule.
- **The 30-second check on a real file**, written in MATLAB because the lab PC runs MATLAB and the check then needs nothing else installed and no file copied off the PC: `check_session_file('<file>')` compares scope, sample rate, record length, `ffttype`, `fftaddwindow` with training's, tests linearity, runs the guard and, if the dose decider ran, recomputes the doses from the file. On the file the trial's SaveAll wrote it says "spectra and settings as in training" (2e-16). It flags a dB file, a file with no records, and the lab's own 6.25 MHz settings.

What the review did not know, and the work turned up:

1. **The lab's own Controller Script is not the training acquisition.** `ScriptTemplate_H3.m` samples at 6.25 MHz × 187,500 points (23.84 Hz bins) with 10 zero-volt bursts; training had 5 MHz × 150,000 (19.07 Hz) and 5. The bin-width guard refuses a number at 23.84 Hz. The decision is the lab's: set the scope to training's settings (the record is 30 ms either way), or refit.
2. **The window is 2 bins off.** The two-AWG scripts drive F and F + 31 Hz and store `f_0` as their mean; the training files stored F. Centred on 2·`f_0` the window moves up 2 bins: median 1.0% in dose (at most 3.7%), M3a median 0.19 points (at most 0.86) ([T0.5b](../../results/online_dose/README.md)). An optional `parameters.NMDoseF0 = AWG.AWG1.Frequency` removes it; the trial ran with it and matches Python's training doses. Whether the lab adds that line is theirs to decide.

## 2E. Older MATLAB: right, small

`load_delivery_models` now says in one line that this MATLAB has no `jsondecode` (R2016b or later) and the readout stays off; the sonication is unaffected. The Java SHA-256 already fell back to `unavailable`. That path is not exercised here (this MATLAB has both). The lab's release is unknown (A20).

## 3. Additions

- **3.1–3.4** (reference menu, scrolling table, export folder, stop tag) are in `DeliveryPredictorTool.m`. I have not seen the window; agents here cannot see figures, and the Stage 1 "a person looks at it" item stays open.
- **3.5** is `check_session_file.m` (above); it is installed with the other files (nine at the time; eleven since BubbleBeat's two were added; twelve since the training-row export, 2026-12-11).
- **3.6, an 8-mouse export, is not done.** The frozen Mice 1–6 fit is what the Mice 7–8 test scored, and a refit on all eight has no test of its own (`notes/current.md`, Open 0). Offering it needs the lab's wish to use the tool prospectively on Mice 9 onward and a decision on how it is versioned and labelled; it is a modelling decision, not an implementation one.
- **3.7** agreed at the time. Later on 2026-12-10 the project reversed it: BubbleBeat is now the default, as a causal refit on Mice 1–8 that is still exploratory (integration-spec v6 §4, `final_model/live.py`). M3a and M2 stay on the dropdown with their tables unchanged. That BubbleBeat refit is not the 3.6 export: 3.6 is about M3a and M2 refit on eight mice, which is still not done.

## What the trial found that the review did not look for

Ours, fixed:

- `NewScopeToolStart` runs `warning off` for the whole session, so the decider's two failure messages (readout switched off; models file unreadable) would have been silent. They now print in red on the command window when warnings are off, and set `lastwarn`.
- The replay of identical spectra (above, 2B).
- **Records of an earlier firing were trusted.** Reading `init_sonication_data` showed that the controller's `Initialize` empties its own arrays but leaves the fields the decider added; the trial then ran it (scenario C). The window preferred a decider's record to the latest zero-volt bursts, so after a re-initialise it divided the new press's doses by the *old* press's baseline. In the trial's press (at half the old zero-volt level) it would have shown **half the true doses** (0.52, 0.35, 1.01, 0.28 for true 1.04, 0.71, 2.02, 0.56): a low dose, the unsafe direction for a delivery readout. The same happens when an operator switches decider mid-session. The decider now stamps each target's fields with that firing's `StartTime` (`NMDoseStart`), and the window, the decider, the stop tag and `check_session_file` use a record, a stop burst or a stored dose only when the stamp matches. A target without a current record takes the latest zero-volt bursts, or shows no dose. Tests: two on the Python engine, three MATLAB checks (`check_baselines.m`) and the trial's scenarios; with the engine trusting every record, or the decider clearing only at a target's first burst, they fail. A file stored before the stamp existed is trusted as before.
- The models file's limits text, shown in the pop-up's info panel, said the dose uses "the session's first zero-volt bursts … once, for the first target". It now describes the per-press baseline (re-exported; the tables are unchanged).

**Run, not only read** (scenarios C, C2 and D of the trial; the lab's controller, devices emulated):

- *The controller initialising again (A13).* With the target list cut from six to four, SONICATE asked "Number of targets changed" (a stand-in answered Yes) and ran `Initialize`: `CONTROLLERNAME` was the lab's decider afterwards, and the dose limit B had armed (0.44) did nothing. All four targets ran their 52 bursts, **all four past it** (doses 1.04, 0.71, 2.02, 0.55). The pop-up's controller row said "dose limit 0.44 is set but NOT ACTIVE: select ScopeTool_Decider_Dose", and no stop tag from the old session was shown. Selecting the dose decider again and firing one target (twice the zero-volt level) restored the stop: target 3 ended at burst 47, the first burst whose dose at that press's baseline reaches the limit (at B's baseline it had ended at 26). A session file saved after the re-initialise lists all four targets as fired under another decider.
- *STOP in the middle of a target (D).* The burst being read when STOP is pressed is dropped (the controller returns before it stores it: 19 bursts stored, STOP during the 20th); `niscope.STOP` stays 1 until the next SONICATE. Firing the target again starts it over, the partial firing gone, with the new press's baseline; every stored and shown dose equals the formula (5e-16) and every record is current.

The lab's code, seen on MATLAB R2026b, **not changed** (listed for the lab, which may not run R2026b at all):

- `for a=1:size(X);` with a matrix is a vector colon operand, which R2026b rejects, in 7 places (`ControlTool.m`, `MoveToImager.m`, `ScopeToolCallback.m`, `PosTool.m`, `Helper Functions/simagescC.m`); the trial's copy changes them to `size(X,1)`.
- SaveAll writes the session file and then its screenshot `print` fails on a figure with UI controls.
- The controller and decider need the Statistics Toolbox (`nanmean`, `nansum`, `nanmax`, `nanstd`); this Mac has stand-ins in `matlab/harness_only/shims/`, never installed.
- With one AWG (`AWG.TWOAWG = 0`), `sonication_data` reaches `error('NATHAN NEEDS TO CODE THIS')` (`ScopeToolController.m:521`, as read). Of the four computers `NewScopeToolStart.m` knows, only the 2XD one sets two AWGs.
- `NBurstsForSonication` is fixed when the script runs (the arrays are sized with it), so it cannot differ between presses.
- `niScope simulate` has only Windows `.mexw64` files and no `MyniScopeReadFFTnew.m`, which the controller calls.
- `ScopeToolController('Initialize')` sets `CONTROLLERNAME` back to `ScopeTool_Decider` unconditionally (line 29) and `init_sonication_data` does not touch what a decider stored: a decider chosen in a Controller Script *before* the `ScopeToolController` line, or kept across a change of the target list, is silently replaced. On a re-initialise the controller also prints `Error stopping timers.SONICATOR` (its own `try`/`catch` around a timer it had already deleted; harmless).

## What is still open

Only the lab, or a person, can close these. A run on the lab PC was dropped on 2026-12-11 (the lab cannot be reached for it), so it stays undone. Open: the lab's review and sign-off of the hook and the decider; a person looking at the Stage 1 and the pop-up windows; rule A3 (waits on the lab's answer about presses); `check_session_file` on one real file; and the lab's MATLAB release. The trial used emulated devices on R2026b, with training's acquisition and a shorter cycle than the lab's, and one recorded session's spectra. It shows our files work inside the lab's own control flow. It does not show the drivers, a real FFT, Windows, or the lab's settings.

## Questions for the lab

1. One target per SONICATE press, or several?
2. Which computer and Controller Script, and which acquisition: 5 MHz × 150,000 (training), or 6.25 MHz × 187,500?
3. The MATLAB release (`ver`) and toolboxes on that PC.
4. Add `parameters.NMDoseF0 = AWG.AWG1.Frequency;` to the two-AWG script?
5. Will someone run `check_session_file` on one saved session file?
6. Should a decider chosen in a Controller Script survive `Initialize`? Today it does not: after a change of the target list the lab's decider is back and an armed dose limit does nothing (the pop-up says so).
