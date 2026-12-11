"""Run the lab's NewScopeTool, with the delivery readout installed, on this machine: emulated scope, AWGs and motor.

Makes a throwaway copy of ``NewScopeTool/`` (the lab's folder is never edited), installs the readout into it with
``scripts/install_newscopetool_readout.py``, applies the trial-only changes (a trial Controller Script made from the
lab's ``ScriptTemplate_H3.m``, and MATLAB R2026b's colon rule), runs
``matlab/harness_only/newscopetool_trial/run_newscopetool_trial.m`` and keeps what it found in
``results/online_dose/newscopetool_trial.json``. The copy, the 200+ MB session file the controller saves and the logs
are deleted afterwards unless ``--keep``. What is emulated and why: ``matlab/harness_only/newscopetool_trial/README.md``.

    .venv/bin/python scripts/export_replay_mat.py      # once: matlab/replay_data/replay_mouse07.mat (git-ignored)
    .venv/bin/python scripts/newscopetool_trial.py     # ~2.5 min
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LAB = ROOT / "NewScopeTool"
HARNESS = ROOT / "matlab" / "harness_only" / "newscopetool_trial"
REPLAY = ROOT / "matlab" / "replay_data" / "replay_mouse07.mat"
OUT = ROOT / "results" / "online_dose" / "newscopetool_trial.json"
MATLAB = os.environ.get("FUS_MATLAB", "/Applications/MATLAB_R2026b.app/bin/matlab")
SCRIPT = "ScriptTemplate_H3.m"

# (pattern, replacement, what): the trial Controller Script's changes to the lab's ScriptTemplate_H3.m
SCRIPT_CHANGES = [
    (r"^(\s*parameters\.workingdirectory\s*=\s*)fullfile\('C:\\Nathan\\data'[^\r\n]*", None, "data folder: the trial's scratch folder"),
    (r"^(\s*niscope\.SampleRate\s*=\s*)6\.25e6;", r"\g<1>5e6;", "SampleRate 6.25e6 -> 5e6 (training)"),
    (r"^(\s*niscope\.NumSamples\s*=\s*)187500;", r"\g<1>150000;", "NumSamples 187500 -> 150000 (training; SampleTime stays 30 ms)"),
    (r"^(\s*parameters\.DummyBursts\s*=\s*)10;", r"\g<1>5;", "DummyBursts 10 -> 5 (training)"),
    (r"^(\s*parameters\.NBurstsForSonication\s*=\s*)100;", r"\g<1>52;",
     "NBurstsForSonication 100 -> 52 (Mouse 7's shortest recorded target; fixed for the session)"),
    (r"^(\s*parameters\.Cycle\s*=\s*)1;", r"\g<1>0.05;", "Cycle 1 s -> 0.05 s (to replay quickly)"),
    (r"^(\s*parameters\.KeepTimeData\s*=\s*)1;", r"\g<1>0;", "KeepTimeData 1 -> 0 (no waveforms are emulated)"),
]
COLON = re.compile(r"(for a=1:size\()([^,()]+)(\);)")  # R2026b: a vector colon operand is an error; older MATLAB used element 1


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(copy: Path, data_dir: Path, install: bool = True) -> dict:
    """Install the readout (unless ``install`` is false: scripts/demo_lab_controller.py's "before") and apply the trial-only
    changes to the copy; return what was changed."""
    if install:
        r = subprocess.run([sys.executable, str(ROOT / "scripts" / "install_newscopetool_readout.py"), "--target", str(copy), "--apply"],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise SystemExit(f"installer failed:\n{r.stdout}\n{r.stderr}")
    colon = {}
    for m in sorted(copy.rglob("*.m")):
        text = m.read_bytes().decode("latin-1")
        new, n = COLON.subn(r"\g<1>\g<2>,1\g<3>", text)
        if n:
            m.write_bytes(new.encode("latin-1"))
            colon[str(m.relative_to(copy))] = n
    src = (copy / "Controller Scripts" / SCRIPT).read_bytes().decode("latin-1")
    done = []
    for pat, rep, what in SCRIPT_CHANGES:
        rep = rep if rep is not None else r"\g<1>'" + data_dir.as_posix() + "';"
        src, n = re.subn(pat, rep, src, flags=re.M)
        if n != 1:
            raise SystemExit(f"{SCRIPT}: expected exactly one line for: {what} (found {n}); has the lab's script changed?")
        done.append(what)
    head = ["% TRIAL COPY of the lab's Controller Scripts/" + SCRIPT + " (scripts/newscopetool_trial.py; never installed). Changed:"]
    head += ["%   " + w for w in done]
    (copy / "Controller Scripts" / "ScriptTemplate_H3_trial.m").write_bytes(("\r\n".join(head) + "\r\n" + src).encode("latin-1"))
    return {"controller_script": SCRIPT, "controller_script_changes": done, "colon_rule_changes": colon}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--lab", type=Path, default=LAB, help="the lab's NewScopeTool folder (copied, never edited)")
    ap.add_argument("--keep", action="store_true", help="keep the copy, the logs and the session file")
    a = ap.parse_args()
    if not (a.lab / "ScopeToolController.m").exists():
        raise SystemExit(f"no ScopeToolController.m in {a.lab}")
    if not REPLAY.exists():
        raise SystemExit(f"{REPLAY.relative_to(ROOT)} is missing: run scripts/export_replay_mat.py first")
    tmp = Path(tempfile.mkdtemp(prefix="nst_trial_"))
    try:
        copy, out = tmp / "NewScopeTool", tmp / "out"
        print(f"copying {a.lab} ...", flush=True)
        shutil.copytree(a.lab, copy)
        changes = prepare(copy, out / "data")
        cmd = f"addpath('{HARNESS.as_posix()}'); run_newscopetool_trial('{copy.as_posix()}', '{out.as_posix()}', '{REPLAY.as_posix()}')"
        print("running MATLAB (about 2.5 min) ...", flush=True)
        with open(tmp / "matlab.log", "w") as log:
            r = subprocess.run([MATLAB, "-batch", cmd], cwd=tmp, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                               timeout=1200)
        res_file = out / "trial.json"
        if r.returncode != 0 or not res_file.exists():
            tail = (tmp / "matlab.log").read_text(errors="replace")[-3000:]
            raise SystemExit(f"MATLAB failed (exit {r.returncode}); log tail:\n{tail}")
        res = json.loads(res_file.read_text())
        res.pop("save_log", None)
        for s in ("A", "B"):
            res[s]["table"] = res[s].pop("text", {}).get("table", [])
        res["lab_controller_sha256"] = sha256(a.lab / "ScopeToolController.m")
        res["lab_script_sha256"] = sha256(a.lab / "Controller Scripts" / SCRIPT)
        res["trial_changes"] = changes
        scenarios = ("A", "B", "C", "C2", "D")
        res["all_ok"] = bool(all(res[s]["ok"] for s in scenarios)
                             and res["session_file"]["verdict"] == "spectra and settings as in training")
        OUT.write_text(json.dumps(res, indent=1) + "\n")
        A, B = res["A"], res["B"]
        print(f"A (six presses, own baselines): ok {A['ok']} | stored vs formula {A['max_rel_err']:.1e} | target 1 vs Python "
              f"{A['target1_vs_python']:.1e} | pop-up vs decider {A['popup_vs_decider']:.1e}")
        print(f"B (one press, dose stop {B['limit']:.3f}): ok {B['ok']} | targets {B['targets_run']} | last bursts {B['last_burst']} "
              f"| stored vs Python {B['stored_vs_python']:.1e}")
        C, C2, D = res["C"], res["C2"], res["D"]
        print(f"C (target list cut, controller initialises): ok {C['ok']} | decider after {C['decider_after']} | window vs formula "
              f"{C['rel_err']:.1e} (old records would be off by {C['old_records_would_be_off']:.2f}) | past the armed limit "
              f"{C['past_limit']} of {C['targets']} | stop tags shown {C['stop_tags_shown']}")
        print(f"C2 (dose decider again, target 3): ok {C2['ok']} | decider vs formula {C2['decider_vs_formula']:.1e} | window vs "
              f"formula {C2['popup_vs_formula']:.1e} | current {C2['current']}")
        print(f"D (STOP in target 2, fired again): ok {D['ok']} | bursts after STOP {D['bursts_after_stop']} | after the refire "
              f"{D['bursts']} | decider {D['decider_vs_formula']:.1e} | window {D['popup_vs_formula']:.1e}")
        print(f"session file: {res['session_file']['verdict']} | SaveAll: {res['save_error'][:60] or 'ok'}")
        print(f"wrote {OUT.relative_to(ROOT)}")
        return 0 if res["all_ok"] else 1
    finally:
        if a.keep:
            print(f"kept {tmp}")
        else:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())
