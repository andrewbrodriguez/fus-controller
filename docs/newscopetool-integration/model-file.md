# The models file, and retraining it

Written 2026-12-11 for the lab and for whoever picks this up later. Status as everywhere in this folder: written and checked
on a Mac with replayed sessions, **not run on the lab PC, not reviewed by the lab.** BubbleBeat is exploratory and post hoc.

The readout is three layers, and only the first is the lab's:

| Layer | What | Who changes it |
|---|---|---|
| the lab's controller | `ScopeToolController.m` and the Controller Scripts. At most **one added line** (the hook, [`hook.patch`](../../matlab/hook.patch)) plus the lines that select the decider | the lab, after review |
| our logic | the `.m` files in [`matlab/`](../../matlab/) (the installer's list). They hold **no model number**: not a coefficient, not a table, not a feature constant | us |
| the model | one frozen file, `delivery_models.json`, next to those `.m` files | **anyone, by retraining and dropping in a new file** |

Everything the readout shows that a model decides (the predicted fraction and its band, the dose range it applies to, the
settings it requires, the limits text, the record the window quotes) is read from that file when the readout starts. Its
SHA-256 is printed on the console, shown in the window, and stored with every session, so a saved session says which model it
ran. The tool does no fitting: a file that is wrong in a way the readout can detect is **refused whole, with a message**, the
window shows nothing, and the sonication goes on as it would have.

## Dropping in a new file

1. Put the new file next to the readout's `.m` files, named `delivery_models.json`. Keep the old one under another name.
2. Start the readout the way you always do. The console says `Dose readout ready: models <date> (sha256 <12 characters>)`, or
   says why it is off. The same twelve characters are in the window's footer.
3. To check a file without a session: `[m, msg, sha] = load_delivery_models('<path>')`. `m` is empty and `msg` says why when
   the file is refused. This is the loader the readout itself uses, so it is the judge on the lab PC.

A file may hold any of the three models. The first one in it is the readout's default. `M3a` and `M2` (dose-only, tested on
two mice, scored once) are optional: a file with only BubbleBeat works, and so does one with only the dose models.

## Retraining BubbleBeat

BubbleBeat is the default model: dose, plus a level term (how closely the controller held its harmonic goal on this mouse's
earlier targets) and a sync term (how the harmonic and wideband levels moved together on this target). The tool refits its
**coefficients, ridge strengths, dispersion, feature ranges, predictive-quantile table and leave-one-mouse-out record** from a
table of targets that have a measured delivery. Python 3 with numpy, scipy and pandas and this repository's `final_model/` and
`src/fus/` are enough: no acoustic zip, no histology pipeline, nothing to install.

**1. Run sessions with `ScopeTool_Decider_Dose` selected**, so that every target's own zero-volt baseline is stored with the
session, and save the whole session at the end (the controller's `SaveAll`). One session file is one animal: the level and
sync terms refer to the targets fired earlier *in that file*, exactly as they do live.

**2. Export each saved session's targets** (MATLAB, base product):

```matlab
T = export_training_rows('C:\data\data_20261215_101500.mat', 'Mouse', 11, 'CSV', 'rows_mouse11.csv');
```

One row per target, worked out with the readout's own `dose_update` and `bubble_update` as the readout showed it at the
target's last burst, so what the model is fit on cannot differ from what it will be shown. A row that the readout's own checks
would not trust (wrong carrier or bin width, no zero-volt baseline, no burst at the goal yet, fewer than 45 bursts with both
levels) is written with `valid = 0` and the reason in `why`. Two files of one animal need different `target` numbers; the fit
refuses a `(mouse, target)` that appears twice.

**3. Add the labels.** `k` and `n` are the GFP+ cells and the cells counted in the target's region, from the lab's histology.
Delete the rows with `valid = 0` (the fit refuses them until you do). *The labels must mean what the project's did:* its `k`
and `n` are pipeline B's counts (`fus.cells`, [`docs/gfp-cell-tagging.md`](../gfp-cell-tagging.md)): NeuN cells that StarDist
finds in the target's region on the anti-GFP section, and those among them whose anti-GFP is at least 4.05 times that slice's
own background. Counts made another way are a different outcome, and the model would be a model of that.

**4. Append the rows** to a copy of [`data/delivery_training_targets.csv`](../../data/delivery_training_targets.csv), the 47
targets of Mice 1–8 the shipped model was fit on, so that the fit sees all of them. The columns are the contract:

| column | meaning |
|---|---|
| `mouse` | animal id (integer): targets of one mouse share an unknown offset in the model |
| `target` | the target's id within the mouse (integer, unique per mouse) |
| `order` | optional, the target's firing order |
| `dose` | the dose at the target's last burst |
| `k`, `n` | GFP+ cells, cells counted (0 ≤ k ≤ n, n ≥ 1) |
| `u3c`, `dz7`, `dz8` | BubbleBeat's three causal features at the target's last burst, standardised with the file's constants |

At least 3 mice and 20 targets, or the fit refuses (a mouse offset and a leave-one-mouse-out record mean nothing below that).
Extra columns (those of the export) are ignored.

**5. Refit:**

```bash
python scripts/fit_delivery_model.py --table my_table.csv --base matlab/delivery_models.json --out new_models.json
```

`--base` is the file being replaced; it supplies what a refit must not change (below). The command checks the table, fits,
checks the new file against the same rules MATLAB's loader applies (`src/fus/modelfile.py`) and, if it finds MATLAB, runs
`load_delivery_models` on it too. It prints the leave-one-mouse-out record, **which is the model's only test**: compare it with
the record of the file you are replacing (the window's *Model info* shows that one) before you drop the new file in. It takes
about four minutes on a laptop at its default settings (`--replicates 400 --no-seed-check` takes under half a minute and
makes the table noisier; the command says how noisy). Run on the committed table, it writes the shipped BubbleBeat entry's
coefficients, table and Monte-Carlo figures bit for bit.

**6. Drop it in** (above). `new_models.json` carries a `RETRAINED …` line in the model's limits, with the table's SHA-256 and
the SHA-256 of the file it replaced, so the window says it is a refit.

### What a retrain keeps, and what it cannot do

- **The feature definition is kept.** The file declares `feature_set: "bubblebeat_v1"`: the standardising constants, the burst
  counts a feature waits for (10 and 45), the acquisition settings it requires, and the code in `matlab/bubble_update.m`. The
  loader refuses a file that names a feature set it does not implement, because a file fit on other features would load and
  give wrong numbers; the command stops if its base was fit on other constants. A new feature is new MATLAB code, not a new file.
- **`M3a` and `M2` are carried over untouched**, with their own test records. They are pre-registered models fit on Mice 1–6,
  and this tool does not refit them.
- **The dose definition, the settings the dose needs (837 kHz carrier and 19.07 Hz bins, each within 1%; at least 3 zero-volt baseline bursts; no interleaved bursts) and the limits that
  do not quote numbers are carried over** from the base file. The limits that quote the fit's numbers are rewritten; the rest
  have not been re-reviewed, and the note says so.
- **A refit's record is the causal one only.** The shipped record also holds `as_fitted`, the score of the non-causal BubbleBeat
  (sync centred on the whole session, level from all six targets) that the project quoted as a ceiling; nothing in the readout
  reads it, and it needs whole sessions the table does not carry, so a refit leaves it out and says in `source` that the record
  was computed from the table.
- **A refit is exploratory.** With eight mice the leave-one-mouse-out record has wide error bars (the shipped one has Δelpd
  +1.18, SE 1.65, over dose alone, and is better for 4 of 8 mice). A few new mice can move the coefficients a lot, and no
  held-out test exists unless you keep some mice out of the table yourself.
- **The `dose` column is not the same thing in the two sources.** The project's 47 rows use each recording's own baseline; a
  session's rows use the baseline the controller recorded before the press that fired the target, which targets 2 onward of a
  longer press share with the first (the file's limits quote the size of the difference). On Mice 7–8 replayed as one press
  it moves individual doses by up to 16%. Training on the session's own doses is the point (the model then sees live doses), but
  the table mixes the two until enough session rows exist.
- **It was never run on the lab PC**, and the lab's labels have never been through it. The round trip that *is* checked: a
  refit from the committed table reproduces the shipped BubbleBeat entry's coefficients and quantile table exactly
  (`tests/test_retrain.py`, and the export's output diff when the file was rebuilt on 2026-12-11).

## The file, field by field

`schema` 2. JSON, one object. Numeric arrays are written one per line so that a diff of two files is readable.

| Field | What |
|---|---|
| `schema`, `created`, `git_head`, `script` | version of the layout (the loader refuses any other), the date, and what wrote it |
| `dose_definition`, `dose` | the dose in words, and its constants: window half-width (20 bins), offset (5), scale (1e4), the range |
| `requires` | the settings the models were fit under: `f0_hz`, `f0_rel_tol`, `df_hz`, `df_rel_tol`, `min_baseline_bursts`, `interleave_low`. Outside them the readout shows no number |
| `quantile_levels` | always `[0.05, 0.25, 0.5, 0.75, 0.95]` |
| `grid.log_dose` | the log-dose grid the dose models' tables are on (increasing, ≥ 2 points); `dose.range` must be its ends |
| `models` | by name, in order; **the first is the default** |
| `limits`, `test_record_note` | the file-level limits, shown in the window's info panel |
| `seed_check` | how far a second Monte-Carlo seed moves a table (or `null`) |

A model needs `title`, `badge`, `summary`, a table and a record (`record`, or `test_mice_7_8` for the pre-registered two), and
optionally `limits` and `source`. Its `kind` is `dose` (a table over the file's log-dose grid) or `eta` (a table over the
model's own linear predictor: BubbleBeat). An `eta` model also needs `feature_set`, `eta_grid`, `dose_range`, `coefficients`
(`beta0`, `beta1`, `gamma`, `u_mean`, `theta`), `features` (the constants, the ranges the features were fit over, the burst
counts and `requires`), and `fit`. A table has one row per grid point and five fractions between 0 and 1 in order (a table whose
quantiles cross is refused).

The rules are written once in Python, [`src/fus/modelfile.py`](../../src/fus/modelfile.py), and once in MATLAB,
[`matlab/load_delivery_models.m`](../../matlab/load_delivery_models.m). `tests/test_modelfile.py` holds the two to the same
verdict, with a message that names the same cause, on 45 files (6 acceptable, 39 broken in one way each). MATLAB's loader is
the judge on the lab PC.

## What was checked, and what was not

Checked on this Mac (MATLAB R2026b, base product), 2026-12-11:

- `matlab/run_checks.m`, 51 checks (three are new): `export_training_rows` on saved Mice 7–8 sessions gives the readout's dose
  (to 2.5e-16 relative) and the training table's features (to 3.9e-11); the loader refuses an old schema, an unknown feature
  set and a mis-shaped table with a message naming the cause; a file **without M3a**, dropped in next to scratch copies of the
  readout's files ([`matlab/check_drop_in.m`](../../matlab/check_drop_in.m)), loads, runs the decider and the window with
  BubbleBeat as the default, and is the file the decider's stored SHA-256 names.
- the same drop-in check on the output of `scripts/fit_delivery_model.py` (`tests/test_retrain.py`, with `FUS_TEST_MATLAB=1`);
- the lab's own controller run with the rebuilt file, devices emulated (`scripts/newscopetool_trial.py`, all five scenarios);
- the command run end to end on the committed table: valid file, MATLAB's loader accepts it.

Not checked: any run on the lab PC; a table with the lab's own labels; a retrain on a different carrier, bin width or
controller (the file's `requires` would refuse the session, by design); that the lab's histology gives counts the model's
`k` and `n` mean.
