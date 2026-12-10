# NewScopeTool trial (harness only)

The lab's `NewScopeTool`, with the delivery readout installed, run on a machine without its hardware. Run it with
`scripts/newscopetool_trial.py`, which makes a throwaway copy of `NewScopeTool/` (the lab's folder is never edited),
installs the readout into it, applies the trial-only changes below, runs `run_newscopetool_trial.m` in MATLAB and keeps
the result in `results/online_dose/newscopetool_trial.json`. Nothing in this folder is installed on the lab PC.

**What runs as the lab wrote it:** `NewScopeToolStart`, the Controller Script, SONICATE (`start_stop`), `getDummys`,
the per-target timer, `sonication_data`, `feval(parameters.CONTROLLERNAME)` (here `ScopeTool_Decider_Dose`, which calls
the lab's `ScopeTool_Decider`), the hook, and SaveAll.

**What is emulated** (the device code is Windows-only: NI-SCOPE `.mexw64`, the PicoScope SDK, VISA, serial):

| File | Stands in for |
|---|---|
| `MyniScopeReadFFTnew.m` | the PicoScope 3403D read: serves one recorded session (`matlab/replay_data/replay_mouse07.mat`). Zero-volt bursts (called from `getDummys`) get the session's `NMPREs` in turn; sonication bursts get the recorded spectrum of (target, burst). Only the 241 recorded bins around 2 f0 hold data; the rest is a fixed positive floor. |
| `MyniScopeInitiateMeasurement.m` | arming the PicoScope |
| `VelmexCOM.m` | the motor: answers `R` (ready) |
| `strel.m`, `imdilate.m` | Image Processing Toolbox functions `MoveToImager` uses to draw the focus (start-up only) |
| `../shims/nanmean.m`, `nansum.m`, `nanmax.m`, `nanstd.m` | Statistics Toolbox functions the lab's controller and decider call, put on the path only when MATLAB lacks them |

The AWGs need no stand-in: `Devices/AWG simulate` is a no-op, and `handles.obj1`/`obj2` are text files that receive the
SCPI commands the controller sends. The set-up is the 2XD computer's (DIMJ569L84): PicoScope 3403D and two AWGs
(`AWG.TWOAWG = 1`, `AWG.AWG1`/`AWG2` built as its `TwoAWG('Initialize')` builds them). With one AWG, `sonication_data`
stops at `error('NATHAN NEEDS TO CODE THIS')` for any non-zero voltage.

**Trial-only changes to the copy** (each is listed in the result file):

- the Controller Script is `ScriptTemplate_H3.m` (837 kHz) with: a scratch data folder; `SampleRate` 5 MHz and
  `NumSamples` 150,000 (training; the lab's scripts say 6.25 MHz and 187,500, 23.84 Hz bins, which the readout
  refuses); `DummyBursts` 5 (training); `NBurstsForSonication` 52 (Mouse 7's shortest recorded target: the controller
  lays out storage per target with the count it had when the script ran, so it must not change between presses);
  `Cycle` 0.05 s (to replay quickly); `KeepTimeData` 0 (no waveforms are emulated);
- `for a=1:size(X);` becomes `for a=1:size(X,1);` in the lab files that have it: MATLAB R2026b rejects a vector colon
  operand, older releases used its first element, which is what the change computes.

**Seen on R2026b and left alone:** the controller's SaveAll writes the session file, then its screenshot (`print` of a
figure with UI controls) fails; NewScopeToolStart turns every warning off for the session (`warning off`), which is why
`ScopeTool_Decider_Dose` prints its two failure messages in red when warnings are off.
