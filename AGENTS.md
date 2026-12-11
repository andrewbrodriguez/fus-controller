# AGENTS.md — FUS controller project

Mapping acoustic emissions recorded during focused-ultrasound BBB opening to how much AAV
actually reached the tissue. Background and study design: [README.md](README.md). Charter and
weekly plan: [ARCH.md](ARCH.md).

**The project is complete and handed off (2026-12-11).** **Read [`notes/current.md`](notes/current.md) first** — it is the
final state: what works, what is not verified, what was left open. The root [README.md](README.md) has a "Start here" section.

## Environment

Use `.venv/bin/python`. It is Python 3.12 with the project installed editable, so no
`PYTHONPATH` is needed. System `python3` is 3.9 and will not work.

```bash
.venv/bin/python -m pytest tests -q          # 274 tests: archive, extraction, geometry, orientation, ROIs, cells, online dose/readout/decider/installer, BubbleBeat's live features, the models file's rules and the retrain command (5 MATLAB-run tests need FUS_TEST_MATLAB=1)
.venv/bin/python -m pytest final_model -q    # 31 tests (the exploratory package, see Layout)
(cd burst_ml && .venv/bin/python -m pytest -q)   # 63 tests; own environment
```

Jupyter kernel: **Python 3.12 (fus-research .venv)**.

## Commands

```bash
# acoustic: one recording, or a whole day to CSV
.venv/bin/python -m fus Mouse_Cntr_01_Target1          # read from data/acoustic/US_Data.zip
.venv/bin/python -m fus --mouse 1 2 3 4 5 6 --csv results/day1.csv --quiet

# tissue: export sections (needs QuPath 0.7), then measure
.venv/bin/python -m fus.histology export data/histology/Mouse_01/Image.vsi \
    data/processed/histology/Mouse_01/ds4
.venv/bin/python -m fus.histology measure data/processed/histology/Mouse_01/ds4/section_s*.ome.tif \
    --csv results/histology/mouse01_slots.csv

# Mouse 2+: use notebooks/ingest_new_histology.ipynb (export, napari clicks, measure,
# napari review). Finetuning is separate (napari; GUI, run it yourself):
.venv/bin/python scripts/finetune_rois.py             # every kept section, all mice
.venv/bin/python scripts/finetune_rois.py --mouse 6   # one animal
# The pieces, for reference:
.venv/bin/python -m fus.histology export data/histology/Mouse_02/Control_02_Slide_01.vsi \
    data/processed/histology/Mouse_02/ds4 --prefix slide01
.venv/bin/python -m fus.orientation data/processed/histology/Mouse_02/ds4/*.ome.tif \
    data/processed/histology/Mouse_01/ds4/section_s*.ome.tif
.venv/bin/python -m fus.histology measure data/processed/histology/Mouse_02/ds4/*.ome.tif \
    --orientation data/section_orientation.csv --csv results/histology/mouse02_template_slots.csv
# with --orientation, measure uses each section's finetuned shapes (data/roi_locations.csv)
# where saved, like the notebook's Measure cell; --template-only for plain template circles

# join dose to delivery, and the README example figure
.venv/bin/python scripts/mouse01_dose_vs_coverage.py
.venv/bin/python scripts/benchmark_mouse01.py          # hand placement vs Mouse 1 answer key
.venv/bin/python scripts/slices_dose_delivery.py       # per-slice + pooled dose vs coverage
.venv/bin/python scripts/reference_target.py           # the constant 120-burst/0.75 treatment, all mice (run after the line above)
.venv/bin/python scripts/region_delivery.py           # delivery by brain region, dose-adjusted (run after slices_dose_delivery.py; ~1 min)
.venv/bin/python scripts/dose_delivery_by_region.py   # every target on one axis, dose vs delivery, coloured by region (run after the two above)
.venv/bin/python scripts/leave_one_out.py           # pooled dose vs delivery without each mouse, then without each target
.venv/bin/python scripts/mouse_effect.py            # within-mouse trends, mouse-to-mouse levels, levels vs acoustics (reads the zip; ~10 s)
(cd burst_ml && .venv/bin/python -m bml.run)        # pre-registered burst models, LOAO on Mice 1-6 (~20 min; --force after labels change). bml.data is pinned to Mice 1-6 (PREREGISTERED_MICE) although the labels file now holds 8; mice=None is the later pooled step
(cd burst_ml && .venv/bin/python -m bml.external score)  # external test: frozen Mice 1-6 fits vs Mice 7-8 (plan_external.md); scored once 2026-11-29. Never re-run `predict`
.venv/bin/python scripts/external_template_sensitivity.py  # pipeline A on plain template circles, Mice 7-8: the plan's sensitivity (~1.5 min; writes mouse0[78]_template_only_slots.csv and burst_ml/results/external_m7_m8/template_only_*.csv)
.venv/bin/python -m final_model.evaluate            # exploratory, post hoc: BubbleBeat/BubbleGPS vs 2nd-harmonic AUC, LOAO on Mice 1-8; rewrites final_model/results/ (final_model/SPEC.md)
.venv/bin/python -m final_model.nested_check        # does the sync gain survive choosing the feature inside the training folds? (~2 s; writes final_model/results/nested_check_{A,B}.csv)
.venv/bin/python scripts/sonication_eda.py           # design, controller, noise; all 24 mice from the zip (~6 min first run, then ~40 s)

# pipeline B: ROI -> StarDist cells -> GFP-tagged cells (needs the git-ignored .venv-stardist: build it as docs/gfp-cell-tagging.md says)
.venv/bin/python -m fus.cells --mouse 2 --section slide04_s3     # ~1-1.5 min per section
.venv/bin/python -m fus.cells --mouse 2 --all                    # every clicked section

# NewScopeTool delivery readout (docs/newscopetool-integration/, matlab/README.md); the lab's NewScopeTool/ is never edited, only scratch copies
.venv/bin/python scripts/dose_parity_check.py       # Stage 0: online dose vs extract.py, baseline/window/window-centre/gain sensitivity; writes results/online_dose/ (~2 s)
.venv/bin/python scripts/check_training_fft.py      # A2: the stored training spectra vs the PicoScope code's formula on their stored waveforms; results/online_dose/training_fft_check.csv (reads the zip; ~4 min)
.venv/bin/python -m final_model.live                # exploratory: the causal BubbleBeat refit the readout's default runs; LOAO on Mice 1-8 against dose alone and the fitted model; writes final_model/results/live_bubblebeat_* (~10 s)
.venv/bin/python scripts/export_delivery_training_table.py  # data/delivery_training_targets.csv: the 47 rows BubbleBeat is fit on, from final_model.live (run it first); --check compares the committed file with a fresh build
.venv/bin/python scripts/export_delivery_models.py  # matlab/delivery_models.json (schema 2): BubbleBeat (first, the default; fit from that table by final_model/retrain.py) and M3a, M2 from the frozen Mice 1-6 draws; also a second-seed check (~10 min; run Stage 0 first: its summary feeds the limits text)
.venv/bin/python scripts/fit_delivery_model.py --table my_table.csv --base matlab/delivery_models.json --out new_models.json  # the lab's retrain: BubbleBeat refit from a table of targets, M3a/M2 carried over, checked by the loader's rules and by MATLAB when found; needs numpy/scipy/pandas only, ~4 min (docs/newscopetool-integration/model-file.md)
.venv/bin/python scripts/export_replay_mat.py       # matlab/replay_data/*.mat for the MATLAB harness (git-ignored; reads the zip)
.venv/bin/python scripts/sim_delivery_popup.py --mouse 7   # Stage 1 replay GUI (PyQt6; GUI, run it yourself); --headless --mouse 7 --dump-csv out.csv needs no display
/Applications/MATLAB_R2026b.app/bin/matlab -batch "cd matlab; run_checks"   # Stage 2, 51 checks: parity, globals untouched, close/reopen, timing, the decider ScopeTool_Decider_Dose (stop rule, faults), the lab's own decider on made-up spectra, per-target baselines, the saved-session check, BubbleBeat, the retrain path (training-row export, loader refusals, a models file without M3a dropped in) (~30 s); rewrites results/online_dose/matlab_* (timings move a little each run)
.venv/bin/python scripts/install_newscopetool_readout.py --scratch --apply   # the one-line hook + the twelve files (decider included, selected by nothing) into a throwaway copy; matlab/hook.patch is the same change for the lab to review
.venv/bin/python scripts/demo_lab_controller.py --readout --targets 6 --cycle 0.25   # to WATCH it: the lab's real controller GUI in MATLAB's desktop on emulated devices (omit --readout for the lab's code as it is; --models FILE drops in another models file; docs/newscopetool-integration/README.md)
.venv/bin/python scripts/newscopetool_trial.py      # Stage 2b: the lab's own controller run on a scratch copy with emulated scope/AWG/motor, readout installed (~1.5 min; needs export_replay_mat.py once); writes results/online_dose/newscopetool_trial.json

.venv/bin/python scripts/mouse01_example_figure.py
```

## Layout

| Path | What |
|---|---|
| `src/fus/extract.py` | Acoustic feature extraction; port of the lab's MATLAB script |
| `src/fus/histology.py` | Whole-slide scan → GFP coverage per target |
| `scripts/` | One-off analyses and figure generators; `scripts/qupath/` holds Groovy |
| `docs/` | Method write-ups; `docs/decisions/` holds decision records |
| `notes/` | Meeting notes and the current-state file |
| `data/` | Only the summary sheet is tracked; raw data is git-ignored (see `data/README.md`) |
| `results/` | Generated CSVs and figures |
| `src/fus/orientation.py`, `src/fus/rois.py` | napari tools: orientation clicks, review, finetuned target shapes |
| `src/fus/archive.py` | Reads recordings straight out of `data/acoustic/US_Data.zip` (all 24 mice). The zip is the **only copy**: don't unpack it or keep extracted copies |
| `src/fus/cells.py` | Pipeline B: per-ROI cell counts and GFP+ fraction (StarDist via `scripts/stardist_segment.py`) |
| `notebooks/` | `ingest_new_histology.ipynb` (per-animal workflow), `cell_pipeline_one_slice.ipynb` (A vs B on one slice), `view_slice.ipynb` (full-resolution viewer) |
| `.venv-stardist/` (not in the repo) | StarDist's own environment, used by `fus.cells`; build it as `docs/gfp-cell-tagging.md` says. The old `segmentation_alpha/` pilot folder was removed 2026-12-11 (git commit `925bdac`) |
| `src/fus/online.py`, `replay.py`, `readout.py`, `bubble.py` | NewScopeTool readout, Python side: the online dose engine and delivery-table lookup, the replayed session stream, the readout's state, BubbleBeat's live features (Stage 0/1; `docs/newscopetool-integration/`) |
| `matlab/` | NewScopeTool readout, MATLAB side: the pop-up `DeliveryPredictorTool.m`, the decider `ScopeTool_Decider_Dose.m` (the lab's decider plus dose and prediction; opt-in dose stop; selected by `parameters.CONTROLLERNAME`), `bubble_update.m` / `predict_bubble_core.m` (BubbleBeat, the default model: exploratory), `delivery_models.json` (the frozen model, schema 2, no model number lives in any `.m`; a retrained file is dropped in), `export_training_rows.m` (a saved session's per-target dose and features, for a retrain), `check_drop_in.m` (a test of ours: a models file dropped next to scratch copies of the readout), `hook.patch` (the one-line change, for the lab to review), `check_session_file.m` (the 30-second check of one real saved session, for the lab PC), harness and checks (`harness_only/` holds stand-ins that are never installed, including the emulated devices of the Stage 2b trial). See `matlab/README.md` |
| `burst_ml/` | Pre-registered burst-level models (`README.md`, own `.venv`) and the Mice 7–8 external test (`plan_external.md`, frozen fits). `bml.data` defaults to Mice 1–6 |
| `final_model/` | **Exploratory, post hoc, not pre-registered:** BubbleBeat/BubbleGPS against 2nd-harmonic AUC, built 2026-11-29 after the Mice 7–8 labels existed. Its Mice 7–8 "external" numbers refit only the coefficients on Mice 1–6; the features and models were chosen with all eight mice visible, so don't quote them as an external test. `nested_check.py` tests the feature choice only (`notes/current.md`). `live.py` is the causal refit behind the readout's default model, BubbleBeat: still exploratory, leave-one-mouse-out only. `retrain.py` is that fit from a CSV of targets (`data/delivery_training_targets.csv`), the part a lab can re-run without the project's data: `scripts/fit_delivery_model.py` |

Code removed on 2026-11-29 (3D reconstruction, the 15-feature screen, the encoder and learners, the Cellpose
comparison, the Mouse 2 join script) is in git tag `pre-simplification-2026-11-29`: `git show pre-simplification-2026-11-29:<path>`.

## Ground rules

- **Raw data is the source of truth, not the summary sheet.** `Mouse_Controller_Data.xlsx`
  has rotated rows for Mouse 1 (rows 3–6 carry other runs' values), and `Mean MPa` / `Mean MI`
  are fixed multiples of voltage rather than measurements.
- **Recording → target:** `TargetN` was fired at position N for every animal except Mouse 1.
  `data.niscope.tracktime` gives each recording's acquisition time, so firing order is always
  recoverable. See `data/README.md`.
- **Orientation comes from a person, not the fit.** From Mouse 2 on, sections are mounted at
  any rotation and the target pattern nearly matches itself turned 180°, so a person clicks each
  section's centre, front and notch side in `notebooks/ingest_new_histology.ipynb`
  (→ `data/section_orientation.csv`), and reviews the placements there too.
  The tool is a GUI; an agent can't run it for the user. Don't
  infer them from GFP — that would bake the dose–delivery answer into the measurement.
- **Delivery is measured on the anti-GFP stain (TRITC)**, not native GFP (FITC).
- **Two delivery measures, same ROIs.** Pipeline A (pixels, `fus.histology`) and pipeline B
  (GFP+ neurons, `fus.cells`). B scores each cell as fold over *its slice's* background
  (median anti-GFP over tissue), because backgrounds differ several-fold between animals. A
  fixed absolute threshold tagged 5–14% of Mouse 1's no-FUS control.
- **One mouse list.** `MICE` in `scripts/slices_dose_delivery.py` is the only place the set of
  imaged animals is written down; `region_delivery.py` and `reference_target.py` import it.
  Adding an animal means editing that tuple, not each script.
- **Template-placed sections leave `target` blank** in `results/histology/mouseNN_template_slots.csv`
  (`measure` fills it only for finetuned ROIs). Map slot → target from the notch click with
  `histology.slot_to_target` and `orientation.is_mirrored`. Reading the column straight
  silently drops those sections.
- **Figures are generated by scripts.** Regenerate; never hand-edit an image.
- **Aggregate figures only.** Commit figures that pool mice (`results/histology/slices/`,
  `results/acoustic_eda/`). Per-mouse, per-section and per-session images are not kept:
  `--figures` on `fus.histology measure` is for local inspection, and its output is
  git-ignored. Per-mouse and per-slice numbers belong in the CSVs.
- **Numbers quoted in `docs/` come from committed CSVs.** If you change a parameter — the ROI
  radius, say — re-run and update every table that quotes a number, in the same pass.
- **Flag assumptions.** `docs/mouse01-dose-delivery.md` keeps an assumptions table with what
  each one rests on; add to it rather than quietly relying on something new.
- Agents here are **text-only**: no reading PDFs or images directly (use `pdftext`, or the
  `.pdf.md` sidecar), and any regenerated figure needs a human to look at it.
