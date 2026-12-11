# NewScopeTool delivery readout

## Putting it in the lab's NewScopeTool (the whole job)

Start from the lab's untouched `NewScopeTool` folder. Two jobs: **copy 12 files in, edit 2 places** (the controller, and your Controller Script).

**1. Copy these 12 files from this repo's `matlab/` into the `NewScopeTool` folder** (next to `ScopeToolController.m`):

```
DeliveryPredictorTool.m      predict_delivery_core.m   delivery_text.m           check_session_file.m
ScopeTool_Decider_Dose.m     bubble_update.m           delivery_guard.m          export_training_rows.m
dose_update.m                predict_bubble_core.m     load_delivery_models.m    delivery_models.json
```

**2. Edit `ScopeToolController.m`: add one line** in the live-plot block (about line 637), right after the
`ScopeToolController('Update Live Spectra'); drawnow limitrate;` line:

```matlab
try DeliveryPredictorTool('Update'); catch; end
```
(Exact diff: [`matlab/hook.patch`](../../matlab/hook.patch). This line is what makes the window update every burst. The `try`
means a readout problem can never stop a sonication.)

**3. Edit the Controller Script you run with** (e.g. `ScriptTemplate_H3.m`): add these four lines **after** the line that calls
`ScopeToolController`, and before you press SONICATE:

```matlab
parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';   % use our decider (it runs the lab's decider first, voltage unchanged)
parameters.NMmaxDose      = inf;                        % dose stop OFF. Leave it off.
parameters.NMDoseF0       = AWG.AWG1.Frequency;         % two-AWG scripts only
ScopeTool_Decider_Dose;                                 % warm-up, so burst 1 isn't slow
```

That is everything. No other lab file is touched. To undo it, delete the 12 files, the one line, and the four lines.

**Before a real run:** run `check_session_file('<a saved session>.mat')` (30 seconds). It says whether your acquisition
settings match what the model was trained on (5 MHz, 150,000 samples, 5 zero-volt bursts, 837 kHz). The lab's own
`ScriptTemplate_H3.m` is 6.25 MHz and 187,500 samples, which the readout won't give a number for. The first live run
has never happened: nothing here has run on the lab PC or an animal.

*(Python shortcut for the file copy and the hook, on a copy of the folder first:
`.venv/bin/python scripts/install_newscopetool_readout.py --target <NewScopeTool folder> --apply`; `--revert` undoes it.)*

---

# What it is, and how to run it here

Short version: while the lab's NewScopeTool controller is sonicating a target, this adds a little window that says
**how much 2nd-harmonic dose the target has had so far** and **what share of neurons will probably be GFP+ if you stopped now**,
with an honest error band. It only watches. It never changes the voltage the controller sends (an optional dose stop exists,
but it is off by default and nothing says what limit to use).

Status, plainly: built and checked on a Mac with emulated hardware. It has **not** run on the lab PC, on a real animal, or been
reviewed by the lab. The default model (BubbleBeat) is exploratory and was fit after we'd seen all the data. Treat its bands as
"wide and roughly right", not as validated.

## What you see

A MATLAB window next to the controller:

- **Dose so far** for the target being sonicated, updated every burst.
- **"If stopped now"**: predicted % of GFP+ neurons, with a 50% and a 90% band. Bands are wide (often 40+ points). That's the point.
- A **model menu** (BubbleBeat, M3a, M2), a **settings check** (is the scope set up like our training data?), a count of
  safety events, and a table of all six targets.
- Buttons for **Reset**, **Export CSV**, and **Model info / limits**.

## How it fits into the lab's code (three layers)

| Layer | What | Who touches it |
|---|---|---|
| 1. The lab's code | `ScopeToolController.m` and friends | One added line (the "hook") that tells the window to update. Optional: the lab can also pick our decider with `parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';` |
| 2. Our logic | the `.m` files in `matlab/` | us. No model numbers live in these. |
| 3. The model | `matlab/delivery_models.json` | a frozen file written by a Python script. The lab can **retrain it and drop a new one in**. |

Their `NewScopeTool/` folder is never edited by anything here. The installer works on copies.

## Try it (run from the `research` folder)

### 1. Quickest: no windows, just numbers (~10 s)
```bash
.venv/bin/python scripts/sim_delivery_popup.py --headless --mouse 7 --dump-csv /tmp/m7_readout.csv
```
Replays Mouse 7 and prints dose, prediction and the measured GFP+ for each target.

### 2. The MATLAB window on its own
Open MATLAB with its desktop (the window disappears if MATLAB quits, so don't use `-batch`):
```bash
/Applications/MATLAB_R2026b.app/bin/matlab -sd "$PWD/matlab"
```
then in MATLAB's Command Window:
```matlab
sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', true, 'OpenWindow', true, 'Visible', 'on', 'Verify', false);
```
The replay finishes in seconds and leaves the window showing the end of the session. If it isn't visible, run
`DeliveryPredictorTool('Open', 'Visible', 'on')`. Pick a model from the dropdown to compare them.

### 3. The real lab controller, before and after
This runs the lab's actual NewScopeTool GUI on a throwaway copy, with the scope, function generators and motor faked by
replaying Mouse 7's recorded session. First "before" (their code exactly as it is), then close that MATLAB, then "after":
```bash
.venv/bin/python scripts/demo_lab_controller.py                                   # before
.venv/bin/python scripts/demo_lab_controller.py --readout --targets 6 --cycle 0.25   # after
```
- `--targets N` (1-6): how many targets one press fires. `--cycle`: seconds per burst.
- Targets are cut to 52 bursts each (the trial's fixed length), so numbers differ from the full replay.
- Targets 2+ in a press share the first target's zero-volt baseline, which nudges their doses a little. That is a known gap.
- Needs `.venv/bin/python scripts/export_replay_mat.py` once (writes the replay file).

### 4. Run it with a different model file
```bash
.venv/bin/python scripts/demo_lab_controller.py --readout --targets 6 --cycle 0.25 --models /tmp/new_models.json
```
The window's footer shows which file's hash is running.

## Retraining the model (what the lab would do)

The model is just a table of "if the dose-like number is X, here is the spread of GFP+" built from labelled targets. To rebuild:

1. Run sessions with the dose decider selected and save them.
2. In MATLAB, turn each saved session into rows of dose + features:
   `export_training_rows('session.mat', 'Mouse', 11, 'CSV', 'rows.csv')`
3. Add the GFP+ and total cell counts from histology as columns `k` and `n`; drop any row flagged `valid = 0`.
4. Append to a copy of `data/delivery_training_targets.csv` (our 47 targets) and refit:
```bash
.venv/bin/python scripts/fit_delivery_model.py --table my_table.csv --base matlab/delivery_models.json --out new_models.json
```
   Takes about 4 minutes. Add `--replicates 400 --no-seed-check` for a rough 30-second version.
5. Copy `new_models.json` next to the readout's `.m` files as `delivery_models.json`.

The command refuses a bad table or bad file and names the cause. It prints the leave-one-mouse-out score, which is the model's
only test, so read it before trusting the new file. Full details: [`model-file.md`](model-file.md).

What a refit does **not** do: change the features (that's new MATLAB code), or refit M3a and M2 (carried over as they are).
Doses from our 47 rows and from live sessions are calculated slightly differently (up to ~16%), so mixing them mixes two definitions.

## Checking it still works
```bash
.venv/bin/python -m pytest tests -q                                   # Python side
FUS_TEST_MATLAB=1 .venv/bin/python -m pytest tests/test_matlab_readout.py tests/test_retrain.py tests/test_modelfile.py -q
/Applications/MATLAB_R2026b.app/bin/matlab -batch "cd matlab; run_checks"   # 51 MATLAB checks, ~30 s
.venv/bin/python scripts/newscopetool_trial.py                        # the lab's controller, automated (~2 min)
```

## Where things are

| Want | Look at |
|---|---|
| The design and what's been checked | [`integration-spec.md`](integration-spec.md) |
| The model file and retraining in detail | [`model-file.md`](model-file.md) |
| MATLAB files, installing the hook | [`../../matlab/README.md`](../../matlab/README.md) |
| What's still open | [`../../notes/current.md`](../../notes/current.md) |
