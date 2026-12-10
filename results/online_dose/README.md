# Online dose, Stage 0 (145 recordings, 143 targets)

Written by `scripts/dose_parity_check.py`; spec: `docs/newscopetool-integration/local-simulation-spec.md` section 4.
Does the dose a live tool can compute equal the dose the models were fit on, and how far do the live
tool's conveniences (one baseline per session, the controller's band) move it?

| Test | Criterion | Result | |
|---|---|---|---|
| T0.1 parity, every recording | relative error <= 1e-09 | max 1.56e-15 (raw spectra), 1.56e-15 (cached window) | PASS |
| T0.1 parity, per target against `doses.csv` | relative error <= 1e-09 | max 1.56e-15 over 47 imaged sonicated targets (Mouse 1 T1 = its 3 recordings summed) | PASS |
| T0.2 gain (x0.1, x10) | <= 1e-12 | max 1.89e-15 | PASS |
| T0.4 session baseline vs own | rule A3: median |change in log dose| < 0.05, max < 0.15 | median 0.065, 90th percentile 0.149, max 0.230 over 121 non-first targets | FAIL |

## T0.4 baseline source

`NewScopeTool` acquires zero-volt bursts once, for the first target, and zeroes `NMPREs` again before every later target
(`ScopeToolController.m` lines 881 and 342), so a live dose can only use that one baseline. Each mouse's first-fired
recording sets `B`; every other recording's dose is recomputed with it and compared with its own-baseline dose.
Signed median change in log dose +0.018. Through the M3a median prediction that is a
median 1.2 points of GFP+ and at most 5.7 points. Worst mouse:
Mouse 21 (median |change| 0.108). Per recording: `baseline_source.csv`.

## T0.3 the controller's dB number is not dose

Port of `ScopeTool_Decider.m` lines 51-62 (`NMCavH2`) with `fdivider` and `Hcorrection` from each recording's own
zero-volt bursts and `FreqRatios = [2 2 2.5 1.5]`, so H3 is the H2 band. Across targets, Spearman correlation of dose with
the mean of `NMCavH2` over the sonicating bursts: +0.44 (band +/-2000 Hz, `ScriptTemplate.m`) and
+0.47 (+/-900 Hz, `ControlTool.m`); with the sum: +0.86 and +0.85.
While the controller is regulating, `NMCavH2` sits near the goal, so its mean says little about dose. Median within-recording
correlation of the port with the older controller's own stored `HH` (x20): 0.98 (+/-2000 Hz) and
0.99 (+/-900 Hz); a value near 1 would mean the old and new controllers compute the same number.
Per recording: `nmcav_vs_dose.csv`.

## T0.5 window width

Median |change in log dose| against the training window (+/-381 Hz, 41 bins): 0.743 at +/-900 Hz,
1.449 at +/-2000 Hz (max 0.899 and 1.662). Target ranks agree
(Spearman 0.993 and 0.988), but the numbers do not, and the models were fit
on the narrow one. Descriptive only: Spearman of dose with GFP+ fraction over the 47 imaged targets is
0.67 / 0.66 / 0.66 for the three windows (not a model comparison).
`NMbandH2` indices must not be reused for the dose window. Per recording: `window_sensitivity.csv`.

**Window centre (T0.5b).** The lab's two-AWG Controller Scripts drive the AWGs at F and F + 31 Hz and set
`parameters.f_0` to their mean, F + 15.5 Hz; the training files stored F (their `Tracker.FreqRatios(1)` = (2F + 31)/F
shows the same two tones). 2 f_0 is then 31 Hz higher than in training, which moves the window's centre bin up by
2 bins. Median |change in log dose| 0.0101 per recording (signed median +0.0007; max
0.0370); per target 0.0100 (max 0.0370); M3a median
moves 0.19 points (max 0.86) over the 138 targets in the models' range.
Per recording: `window_sensitivity.csv` (`dose_w381_centre_plus31hz`, `centre_shift_bins`). The readout centres on
`parameters.NMDoseF0` when the session sets it and on `f_0` otherwise; the decider's header and `matlab/README.md` give the
Controller Script line, `parameters.NMDoseF0 = AWG.AWG1.Frequency`, that puts the window where training had it. The NewScopeTool
trial (`newscopetool_trial.json`) ran with it and compared the window with 2 f_0.

## T0.6 acquisition settings of the recordings

Carrier [837000.0] Hz; bin width [19.0736] Hz; spectrum length [131072] bins; zero-volt bursts [5].
FFT type / window (`niscope.ffttype`, `niscope.fftaddwindow`) and the tracker settings are in `acquisition_settings.csv`; the
32 fields that differ between recordings are in `acquisition_settings_varying.csv`. Compare them with a live
session before trusting a live dose (integration-spec assumption A2; `matlab/check_session_file.m` does it for one file saved
by NewScopeTool). First recording: ffttype 2.0, window 1.0, sample rate 5000000.0.

## Not written by this script

`training_fft_check.csv` (`scripts/check_training_fft.py`): the stored spectra of four recordings (Mice 1, 7, 8 and 24)
recomputed from their stored waveforms with the formula of the PicoScope code NewScopeTool runs
(`Devices/PicoScope3403Dn/MyniScopeReadFFTnew.m`, `ffttype` 2); the columns give how far they differ. That is the part of
assumption A2 that can be settled from the recordings: the scale of a spectrum NewScopeTool computes for that scope is the
training scale. What the lab's PC is set to at the moment is not in any recording.

`newscopetool_trial.json` (`scripts/newscopetool_trial.py`): the lab's NewScopeTool run on this Mac with emulated devices and
the readout installed (`matlab/harness_only/newscopetool_trial/README.md` says what is emulated).

### The MATLAB readout's results

`matlab/run_checks.m` replays Mice 1-8 through the MATLAB code (`dose_update.m`, `predict_delivery_core.m`,
`DeliveryPredictorTool.m`) and writes `matlab_checks.json` (every check, with the SHA-256 of the models file it ran
against) and `matlab_parity_out.csv` (per recording: session-baseline dose, both models' quantiles, the table text).
`tests/test_delivery_models_parity.py` compares them with the Python engine and with `baseline_source.csv` here.
