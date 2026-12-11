"""Refit BubbleBeat from a table of labelled targets and write a new ``delivery_models.json`` to drop in. For the lab.

    .venv/bin/python scripts/fit_delivery_model.py --table my_targets.csv --base matlab/delivery_models.json --out new_models.json

Needs only numpy, scipy and pandas and the files in this repository (nothing to install: it finds ``final_model/`` and
``src/fus/`` itself): no acoustic zip, no histology. ``--table`` is a CSV with
one row per target that has a measured delivery (columns and meaning: ``final_model/retrain.py``; the 47 targets the shipped
model was fit on are ``data/delivery_training_targets.csv``, so a lab's own targets are appended to that file).
``matlab/export_training_rows.m`` writes each saved session's dose and features in the columns the table wants; the cell
counts (``k``, ``n``) and the mouse id come from the lab's histology.

``--base`` is the file being replaced. It supplies what a refit must not change: the dose definition, the settings the dose
needs, the model entries other than BubbleBeat (M3a and M2 are carried over untouched, with their own test records) and the
limits text. The fit keeps BubbleBeat's feature definition (``feature_set``, the standardising constants and the burst counts):
a different definition is new MATLAB code, not a new file, and this tool stops if the base was fit on one.

What is written: a copy of ``--base`` with its ``BubbleBeat`` entry refit (coefficients, ridge strengths, dispersion, feature
ranges, predictive-quantile table, leave-one-mouse-out record) and the limits that quote the fit's numbers rewritten; the other
limits are carried over and a note says they were not re-reviewed. The new file is checked against the layout the MATLAB loader
enforces (``src/fus/modelfile.py``) before it is written, and, when MATLAB is found, by ``load_delivery_models.m`` itself.

To use it: put the new file next to the readout's MATLAB files as ``delivery_models.json`` (keep the old one). The window and
the decider show the new file's SHA-256, and the decider stores it with every session, so a session says which model it ran.

Exploratory and post hoc, like the model it refits: with few mice, the leave-one-mouse-out record is its only test, and it is
printed at the end. Read it before you copy the file anywhere.
"""

from __future__ import annotations

import argparse
import copy
import datetime as dt
import glob
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for _p in (ROOT, ROOT / "src"):     # final_model is a top-level package of the repo; fus lives in src/ and need not be installed
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from final_model import retrain  # noqa: E402
from fus.modelfile import ModelFileError, dump, require_valid  # noqa: E402

DEFAULT_SEED = 20261209
SEED_CHECK = 777
SEED_CHECK_CRITERION_POINTS = 0.2


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _git_head() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    except Exception:  # not a checkout
        return ""


def _find_matlab(explicit: str | None) -> str | None:
    for c in (explicit, os.environ.get("FUS_MATLAB")):
        if c and Path(c).exists():
            return c
    found = shutil.which("matlab")
    if found:
        return found
    for pat in ("/Applications/MATLAB_*.app/bin/matlab", "/usr/local/MATLAB/*/bin/matlab", "C:/Program Files/MATLAB/*/bin/matlab.exe"):
        hits = sorted(glob.glob(pat))
        if hits:
            return hits[-1]
    return None


def matlab_loads(matlab: str, models_file: Path, matlab_dir: Path) -> tuple[bool, str]:
    """Run ``load_delivery_models`` (the readout's own loader) on the file. (ok, what it said)"""
    cmd = (f"cd('{matlab_dir.as_posix()}'); [m, msg] = load_delivery_models('{models_file.resolve().as_posix()}'); "
           "if isempty(m), fprintf('REFUSED: %s\\n', msg); exit(3); end; fprintf('LOADED\\n');")
    r = subprocess.run([matlab, "-batch", cmd], capture_output=True, text=True, timeout=300)
    out = (r.stdout + r.stderr).strip().splitlines()
    ok = r.returncode == 0 and any(line.strip() == "LOADED" for line in out)
    return ok, " | ".join(line for line in out if line.strip())[-400:]


def refit(table: Path, base_path: Path, *, replicates: int, seed: int, n_nominal: int | None, seed_check: bool,
          quiet: bool = False) -> tuple[dict, dict]:
    """(the new document, a summary). Raises ``TableError`` / ``ModelFileError`` / ``SystemExit`` with a message to show."""
    say = (lambda *a, **k: None) if quiet else print
    t = retrain.read_table(table)
    base = json.loads(base_path.read_text())
    require_valid(base, f"--base {base_path.name}")
    old = base["models"].get("BubbleBeat")
    if old is not None:
        if old.get("feature_set") != retrain.FEATURE_SET:
            raise SystemExit(f"the base file's BubbleBeat is feature set {old.get('feature_set')!r}; this tool fits "
                             f"{retrain.FEATURE_SET!r} only. A new feature definition needs new MATLAB code (matlab/bubble_update.m).")
        want, got = retrain.FEATURE_SET_V1, old["features"]
        off = [k for k in ("mu_u", "sd_u", "mu_z7", "sd_z7", "mu_z8", "sd_z8", "min_sync_bursts", "min_level_bursts", "eps", "requires")
               if got.get(k) != want[k]]
        if off:
            raise SystemExit(f"the base file's BubbleBeat constants differ from the feature definition ({', '.join(off)}): the "
                             "table's features were standardised with the definition's, so a refit would not match the file it replaces")
    nn = int(base["n_nominal"]) if n_nominal is None else int(n_nominal)
    today = dt.date.today().isoformat()
    mice = [int(m) for m in sorted(t["mouse"].unique())]
    base_sha = _sha(base_path)
    note = (f"RETRAINED {today}: BubbleBeat's coefficients, feature ranges, table and record were refit by "
            f"scripts/fit_delivery_model.py from {table.name} ({len(t)} targets of {retrain.mice_text(mice)}, table sha256 "
            f"{_sha(table)[:12]}), replacing the file with sha256 {base_sha[:12]}. The limits above that quote numbers come "
            "from this fit; the others are carried over from that file and have not been re-reviewed.")
    base_limits = old["limits"] if old is not None else None
    baseline = next((s for s in base["limits"] if s.startswith("Each target's dose is divided")), "")

    def limits_fn(rec, dr, f, n_mice):
        fresh = retrain.limits_text(rec, dr, f, baseline, n_mice)
        if base_limits is None:
            return [s for s in fresh if s] + [note]
        return retrain.carried_limits(base_limits, fresh, note)

    say(f"table: {len(t)} targets, {retrain.mice_text(mice)}; fitting (about 4 minutes at the default settings, under half a minute with --replicates 400 --no-seed-check)...")
    d = retrain.training_frame(t)
    rec = retrain.loao_record(d)
    src = {"table": table.name, "table_sha256": _sha(table), "n_targets": int(len(t)), "mice": mice, "base_sha256": base_sha}
    entry = retrain.fit_entry(t, n_nominal=nn, replicates=replicates, seed=seed, limits_fn=limits_fn, record=rec, source_extra=src)
    seed_diff = None
    if seed_check:
        other = retrain.fit_entry(t, n_nominal=nn, replicates=replicates, seed=SEED_CHECK, limits_fn=limits_fn, record=rec,
                                  source_extra=src)
        seed_diff = float(100.0 * np.abs(np.asarray(entry["table"]) - np.asarray(other["table"])).max())
    new = copy.deepcopy(base)
    new["created"] = today
    new["git_head"] = _git_head()
    new["script"] = "scripts/fit_delivery_model.py"
    # the models keep the base file's order (the first is the readout's default); a base with no BubbleBeat gets it first
    new["models"] = ({k: (entry if k == "BubbleBeat" else v) for k, v in base["models"].items()} if old is not None
                     else {"BubbleBeat": entry, **base["models"]})
    sc = base.get("seed_check") or {}
    if seed_diff is not None:
        diffs = {k: v for k, v in (sc.get("max_abs_difference_points") or {}).items() if k != "BubbleBeat"}
        diffs = {"BubbleBeat": seed_diff, **diffs}
        new["seed_check"] = {"seed": SEED_CHECK, "max_abs_difference_points": diffs, "criterion_points": SEED_CHECK_CRITERION_POINTS,
                             "met": bool(max(diffs.values()) <= SEED_CHECK_CRITERION_POINTS)}
    else:
        new["seed_check"] = None
    new = json.loads(dump(new))        # the document exactly as it will read back (lists and floats, not arrays), so it is what is judged
    require_valid(new, "the new file")
    return new, {"record": rec, "entry": new["models"]["BubbleBeat"], "seed_diff": seed_diff, "base_sha": base_sha}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__.split("\n", 2)[2])
    ap.add_argument("--table", type=Path, required=True, help="CSV of labelled targets (final_model/retrain.py describes the columns)")
    ap.add_argument("--base", type=Path, required=True, help="the delivery_models.json being replaced")
    ap.add_argument("--out", type=Path, required=True, help="where to write the new file (never --base itself)")
    ap.add_argument("--replicates", type=int, default=4000, help="predictive draws per posterior draw and eta (default 4000)")
    ap.add_argument("--seed", type=int, default=DEFAULT_SEED)
    ap.add_argument("--n-nominal", type=int, default=None, help="cells in a nominal target region (default: the base file's)")
    ap.add_argument("--no-seed-check", action="store_true", help="skip the second table built to bound the Monte-Carlo noise")
    ap.add_argument("--matlab", default=None, help="path of the MATLAB executable, to run the readout's own loader on the result")
    ap.add_argument("--matlab-dir", type=Path, default=ROOT / "matlab", help="the folder holding load_delivery_models.m")
    ap.add_argument("--no-matlab-check", action="store_true")
    a = ap.parse_args(argv)
    if a.out.resolve() == a.base.resolve():
        print("--out must not be --base: keep the file you are replacing", file=sys.stderr)
        return 2
    try:
        new, info = refit(a.table, a.base, replicates=a.replicates, seed=a.seed, n_nominal=a.n_nominal, seed_check=not a.no_seed_check)
    except (retrain.TableError, ModelFileError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(dump(new) + "\n")
    json.loads(a.out.read_text())  # must parse
    r, e = info["record"], info["entry"]
    print(f"wrote {a.out} ({a.out.stat().st_size / 1e3:.0f} kB, sha256 {_sha(a.out)[:16]}...)")
    print(f"  coefficients: beta0 {e['coefficients']['beta0']:.3f}  beta1 {e['coefficients']['beta1']:.3f}  gamma {e['coefficients']['gamma']:.3f}"
          f"  theta {e['coefficients']['theta'][0]:.3f} {e['coefficients']['theta'][1]:.3f}")
    print(f"  dose range {e['dose_range'][0]:.2f}-{e['dose_range'][1]:.2f}; Monte-Carlo standard error of the table at most "
          f"{e['mc_standard_error_max_points']:.2f} points" + (f"; second seed differs by at most {info['seed_diff']:.3f} "
          f"({'within' if info['seed_diff'] <= SEED_CHECK_CRITERION_POINTS else 'OUTSIDE'} {SEED_CHECK_CRITERION_POINTS} point)"
          if info["seed_diff"] is not None else ""))
    print(f"  record ({r['label']}): RMSE {r['rmse_points']:.1f} points against {r['dose_only']['rmse_points']:.1f} for dose alone; "
          f"{r['inside_90']}/{r['n_targets']} inside the 90% band; delta elpd {r['d_elpd_vs_dose_only']:+.2f} (SE {r['se_d_elpd']:.2f}); "
          f"better than dose alone for {r['mice_better_than_dose_only']} of {len(e['fit']['mice'])} mice")
    if not a.no_matlab_check:
        mat = _find_matlab(a.matlab)
        if mat is None:
            print("  MATLAB not found: check the file there with  [m, msg] = load_delivery_models('<new file>')  before using it")
        else:
            ok, said = matlab_loads(mat, a.out, a.matlab_dir)
            print(f"  MATLAB's loader (load_delivery_models.m): {'accepts it' if ok else 'REFUSES it: ' + said}")
            if not ok:
                return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
