"""Open the lab's NewScopeTool in MATLAB's desktop, with emulated devices, to watch: the lab's controller as it is ("before"),
or with the delivery readout installed ("after"). For a person to look at; nothing here goes to the lab PC.

    .venv/bin/python scripts/demo_lab_controller.py            # before: the lab's controller and decider only
    .venv/bin/python scripts/demo_lab_controller.py --readout  # after: the readout installed, dose decider, pop-up open

Makes a throwaway copy of ``NewScopeTool/`` in the temp folder (the lab's folder is never edited), applies the trial's changes
(``scripts/newscopetool_trial.py``), starts MATLAB with its desktop and fires one SONICATE press over the first targets (default 3) of Mouse 7's recorded
session (52 bursts each, one every 0.5 s). The windows stay open; close MATLAB when done. Needs ``scripts/export_replay_mat.py`` once.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import newscopetool_trial as T  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--readout", action="store_true", help="install the readout and select the dose decider (default: the lab's code as it is)")
ap.add_argument("--targets", type=int, default=3, help="targets fired in the one press, 1-6 (default 3)")
ap.add_argument("--models", type=Path, help="a different delivery_models.json to drop in (e.g. one written by scripts/fit_delivery_model.py); needs --readout")
ap.add_argument("--cycle", type=float, default=0.5, help="seconds per burst (default 0.5)")
a = ap.parse_args()
if not T.REPLAY.exists():
    raise SystemExit(f"{T.REPLAY.relative_to(T.ROOT)} is missing: run scripts/export_replay_mat.py first")
tmp = Path(tempfile.mkdtemp(prefix="nst_demo_"))
copy = tmp / "NewScopeTool"
print(f"copying {T.LAB} to {copy} ...", flush=True)
shutil.copytree(T.LAB, copy)
T.prepare(copy, tmp / "data", install=a.readout)
if a.models:
    if not a.readout:
        raise SystemExit("--models needs --readout")
    shutil.copy2(a.models, copy / "delivery_models.json")
    print(f"dropped in {a.models} as delivery_models.json")
cmd = (f"addpath('{T.HARNESS.as_posix()}'); demo_lab_controller('{copy.as_posix()}', '{T.REPLAY.as_posix()}', "
       f"{str(a.readout).lower()}, {a.cycle}, {a.targets});")
print("starting MATLAB with its desktop; the press runs in the Command Window ...", flush=True)
subprocess.Popen([T.MATLAB, "-desktop", "-r", cmd], cwd=tmp, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                 stderr=subprocess.DEVNULL, start_new_session=True)
print(f"(scratch copy: {tmp}; delete it when done)")
