"""Put the delivery readout into a copy of the lab's NewScopeTool, or take it out again. For the lab's reviewer.

    .venv/bin/python scripts/install_newscopetool_readout.py                       # --check on NewScopeTool/: read-only report
    .venv/bin/python scripts/install_newscopetool_readout.py --scratch --apply     # try it on a throwaway copy (nothing in NewScopeTool/ changes)
    .venv/bin/python scripts/install_newscopetool_readout.py --target D:/NewScopeTool --apply
    .venv/bin/python scripts/install_newscopetool_readout.py --target D:/NewScopeTool --revert

The change to the controller is ONE line, ``matlab/hook.patch`` shows it as a diff:

    try DeliveryPredictorTool('Update'); catch; end

inserted after ``ScopeToolController('Update Live Spectra'); drawnow limitrate;`` in ``ScopeToolController.m`` (inside the
live-plot block, so it runs every ``niscope.NAcquireBeforeUpdate`` bursts). ``--apply`` also copies the readout's files (``FILES``: the
pop-up, the dose decider, what they load, and ``check_session_file.m`` and ``export_training_rows.m`` for saved sessions) into the folder. The script keeps the controller's line endings (the lab's copy is CRLF), writes a backup next to it
(``ScopeToolController.m.before_readout``) and refuses anything it cannot place exactly once. ``--revert`` removes the line
and the copied files and leaves the controller byte-identical to what it was. Nothing here edits the lab's code unless
you point ``--target`` at it and say ``--apply``.
"""

from __future__ import annotations

import argparse
import hashlib
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONTROLLER = "ScopeToolController.m"
BACKUP = CONTROLLER + ".before_readout"
HOOK = "try DeliveryPredictorTool('Update'); catch; end"
ANCHOR = "ScopeToolController('Update Live Spectra'); drawnow limitrate;"
# the pop-up (hooked), the dose decider (selected by name from a Controller Script), what both load, and two tools run by hand on
# saved sessions (check_session_file.m: are its spectra and settings what the models were fit on; export_training_rows.m: the
# per-target dose and features a retrain reads); nothing here is used until one of the first two is switched on
FILES = [
    "DeliveryPredictorTool.m", "ScopeTool_Decider_Dose.m", "dose_update.m", "predict_delivery_core.m",
    "bubble_update.m", "predict_bubble_core.m",
    "delivery_guard.m", "delivery_text.m", "load_delivery_models.m", "delivery_models.json", "check_session_file.m",
    "export_training_rows.m",
]


class InstallError(RuntimeError):
    pass


def _eol(text: str) -> str:
    return "\r\n" if "\r\n" in text else "\n"


def _lines(text: str) -> list[str]:
    return text.split(_eol(text))


def hook_installed(text: str) -> bool:
    return any(line.strip().startswith(HOOK) for line in _lines(text))


def find_anchor(text: str) -> int:
    """Index of the one line the hook goes after; InstallError if there is not exactly one."""
    hits = [i for i, line in enumerate(_lines(text)) if line.strip() == ANCHOR]
    if len(hits) != 1:
        raise InstallError(f"expected the anchor line exactly once in {CONTROLLER}, found {len(hits)}: {ANCHOR}")
    return hits[0]


def insert_hook(text: str) -> str:
    """Text with the hook line after the anchor, indented like it and ended like it. Idempotent."""
    if hook_installed(text):
        return text
    lines = _lines(text)
    i = find_anchor(text)
    indent = lines[i][: len(lines[i]) - len(lines[i].lstrip())]
    lines.insert(i + 1, f"{indent}{HOOK}  % delivery readout, read-only (matlab/README.md)")
    return _eol(text).join(lines)


def remove_hook(text: str) -> str:
    lines = _lines(text)
    keep = [line for line in lines if not line.strip().startswith(HOOK)]
    if len(lines) - len(keep) > 1:
        raise InstallError("the hook line appears more than once; remove it by hand")
    return _eol(text).join(keep)


def _keepends(text: str) -> list[str]:
    """Lines with their own endings kept (str.splitlines would also split on form feeds the controller may contain)."""
    parts = text.split("\n")
    out = [p + "\n" for p in parts[:-1]]
    if parts[-1]:
        out.append(parts[-1])
    return out


def make_patch(text: str, name: str = CONTROLLER) -> str:
    """The one-line change as a unified diff (what ``matlab/hook.patch`` holds), line endings included."""
    import difflib

    new = insert_hook(text)
    return "".join(difflib.unified_diff(_keepends(text), _keepends(new), fromfile=f"a/{name}", tofile=f"b/{name}", n=3))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(target: Path) -> list[str]:
    """What is and is not in place, as lines of text. Reads only."""
    out = []
    ctl = target / CONTROLLER
    if not ctl.exists():
        raise InstallError(f"{ctl} not found")
    text = ctl.read_bytes().decode("utf-8")           # bytes, not read_text: that would hide the CRLF endings
    eol = "CRLF" if _eol(text) == "\r\n" else "LF"
    try:
        out.append(f"anchor: found once (line {find_anchor(text) + 1}), line endings {eol}")
    except InstallError as e:
        out.append(f"anchor: {e}")
    out.append(f"hook line: {'present' if hook_installed(text) else 'absent'}")
    out.append(f"controller sha256 {sha(ctl)[:16]}" + (f"   backup {'present' if (target / BACKUP).exists() else 'absent'}"))
    for f in FILES:
        src, dst = ROOT / "matlab" / f, target / f
        state = "absent" if not dst.exists() else ("identical" if sha(dst) == sha(src) else "DIFFERS from matlab/")
        out.append(f"{f}: {state}")
    return out


def apply(target: Path) -> list[str]:
    ctl = target / CONTROLLER
    text = ctl.read_bytes().decode("utf-8")
    new = insert_hook(text)
    msgs = []
    if new == text:
        msgs.append("hook already present; controller left alone")
    else:
        if not (target / BACKUP).exists():
            shutil.copy2(ctl, target / BACKUP)
        ctl.write_bytes(new.encode("utf-8"))
        msgs.append(f"inserted the hook after line {find_anchor(text) + 1} of {CONTROLLER} (backup: {BACKUP})")
    for f in FILES:
        shutil.copy2(ROOT / "matlab" / f, target / f)
    msgs.append("copied " + ", ".join(FILES))
    return msgs


def revert(target: Path) -> list[str]:
    ctl = target / CONTROLLER
    msgs = []
    text = ctl.read_bytes().decode("utf-8")
    if hook_installed(text):
        ctl.write_bytes(remove_hook(text).encode("utf-8"))
        msgs.append("removed the hook line")
    else:
        msgs.append("hook line was not there")
    backup = target / BACKUP
    if backup.exists():
        if backup.read_bytes() != ctl.read_bytes():
            raise InstallError(f"after removing the hook the controller differs from {BACKUP}; compare them before deleting anything")
        backup.unlink()
        msgs.append("controller is byte-identical to the backup; backup deleted")
    for f in FILES:
        if (target / f).exists():
            (target / f).unlink()
    msgs.append("removed the copied readout files")
    return msgs


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__.split("\n", 2)[2])
    ap.add_argument("--target", type=Path, default=ROOT / "NewScopeTool", help="the NewScopeTool folder (default: the local copy)")
    ap.add_argument("--scratch", action="store_true", help="work on a temporary copy of --target and delete it afterwards")
    ap.add_argument("--write-patch", type=Path, metavar="FILE", help="write the one-line change as a unified diff to FILE (matlab/hook.patch) and stop")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--check", action="store_true", help="report what is in place (default)")
    g.add_argument("--apply", action="store_true", help="insert the hook and copy the readout files")
    g.add_argument("--revert", action="store_true", help="remove the hook and the copied files")
    a = ap.parse_args(argv)
    target = a.target
    if a.write_patch is not None:
        try:
            patch = make_patch((target / CONTROLLER).read_bytes().decode("utf-8"))
        except (InstallError, OSError) as e:
            print(f"error: {e}", file=sys.stderr)
            return 1
        a.write_patch.write_bytes(patch.encode("utf-8"))
        added = sum(1 for ln in patch.split("\n") if ln.startswith("+") and not ln.startswith("+++"))
        print(f"wrote {a.write_patch} ({added} line added)")
        return 0
    tmp = None
    try:
        if a.scratch:
            tmp = Path(tempfile.mkdtemp(prefix="newscopetool_scratch_"))
            target = tmp / "NewScopeTool"
            shutil.copytree(a.target, target, ignore=shutil.ignore_patterns("*.asv", "*.mexw64", "*.mat"))
        if a.apply:
            for m in apply(target):
                print(m)
        elif a.revert:
            for m in revert(target):
                print(m)
        for line in check(target):
            print("  " + line)
        if tmp is not None:
            print(f"  (scratch copy at {target}; deleted on exit)")
    except InstallError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    finally:
        if tmp is not None:
            shutil.rmtree(tmp, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
