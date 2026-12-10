"""The one-line hook and its installer (``scripts/install_newscopetool_readout.py``, ``matlab/hook.patch``).

The installer is the lab's review path: it must change exactly one line, keep the controller's line endings, refuse what
it cannot place once, and undo itself byte for byte. Synthetic controllers cover the logic; the real local copy of
``NewScopeTool/ScopeToolController.m`` (git-ignored, so not on every machine) is checked when it is there.
"""

import importlib.util
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("install_readout", ROOT / "scripts/install_newscopetool_readout.py")
inst = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(inst)

REAL = ROOT / "NewScopeTool" / "ScopeToolController.m"
PATCH = ROOT / "matlab" / "hook.patch"
HAVE_PATCH_TOOL = shutil.which("patch") is not None

BODY = [
    "function ScopeToolController(action)",
    "\tif rem(parameters.index,niscope.NAcquireBeforeUpdate)==0 && graphics.NOADD==0;",
    "\t\tScopeToolController('Update Live AE plots');",
    "\t\tScopeToolController('Update Live Spectra'); drawnow limitrate;",
    "\tend",
    "",
    "\telse",
    "\t\tstop(timers.SONICATOR)",
    "\tend",
    "end",
]


def controller(eol="\r\n", lines=BODY):
    return eol.join(lines) + eol


def _folder(tmp_path, eol="\r\n", lines=BODY):
    d = tmp_path / "NewScopeTool"
    d.mkdir()
    (d / "ScopeToolController.m").write_bytes(controller(eol, lines).encode())
    (d / "ControlTool.m").write_bytes(b"% someone else's file\r\n")
    return d


@pytest.mark.parametrize("eol", ["\r\n", "\n"])
def test_hook_goes_after_the_anchor_with_its_indent_and_line_ending(eol):
    text = controller(eol)
    out = inst.insert_hook(text)
    old, new = text.split(eol), out.split(eol)
    assert len(new) == len(old) + 1
    i = old.index("\t\tScopeToolController('Update Live Spectra'); drawnow limitrate;")
    assert new[i + 1].startswith("\t\t" + inst.HOOK)
    assert new[:i + 1] == old[:i + 1] and new[i + 2:] == old[i + 1:]
    assert ("\n" in out.replace("\r\n", "")) == (eol == "\n") and ("\r\n" in out) == (eol == "\r\n")
    assert inst.remove_hook(out) == text


def test_insert_is_idempotent_and_the_hook_is_spelled_without_checkcode_noise():
    once = inst.insert_hook(controller())
    assert inst.insert_hook(once) == once
    assert inst.hook_installed(once)
    # the spelling that adds no Code Analyzer message to the controller (measured in MATLAB R2026b: 260 messages before and after)
    assert inst.HOOK == "try DeliveryPredictorTool('Update'); catch; end"


@pytest.mark.parametrize("lines", [
    [l for l in BODY if "Live Spectra" not in l],            # anchor missing
    BODY + [l for l in BODY if "Live Spectra" in l],         # anchor twice
])
def test_the_anchor_must_be_there_exactly_once(lines):
    with pytest.raises(inst.InstallError):
        inst.insert_hook(controller(lines=lines))


@pytest.mark.parametrize("eol", ["\r\n", "\n"])
def test_apply_then_revert_is_byte_identical(tmp_path, eol):
    d = _folder(tmp_path, eol)
    before = (d / "ScopeToolController.m").read_bytes()
    other = (d / "ControlTool.m").read_bytes()
    inst.apply(d)
    assert (d / "ScopeToolController.m").read_bytes() != before
    assert (d / "ScopeToolController.m.before_readout").read_bytes() == before
    for f in inst.FILES:
        assert (d / f).read_bytes() == (ROOT / "matlab" / f).read_bytes()
    assert any("present" in line for line in inst.check(d) if line.startswith("  hook") or line.startswith("hook"))
    inst.revert(d)
    assert (d / "ScopeToolController.m").read_bytes() == before
    assert (d / "ControlTool.m").read_bytes() == other
    assert not (d / "ScopeToolController.m.before_readout").exists()
    assert not any((d / f).exists() for f in inst.FILES)


def test_apply_twice_keeps_the_first_backup_and_one_hook_line(tmp_path):
    d = _folder(tmp_path)
    before = (d / "ScopeToolController.m").read_bytes()
    inst.apply(d)
    inst.apply(d)
    assert (d / "ScopeToolController.m.before_readout").read_bytes() == before
    assert (d / "ScopeToolController.m").read_bytes().decode().count(inst.HOOK) == 1


def test_revert_refuses_when_the_controller_changed_in_the_meantime(tmp_path):
    d = _folder(tmp_path)
    inst.apply(d)
    ctl = d / "ScopeToolController.m"
    ctl.write_bytes(ctl.read_bytes() + b"% edited by the lab after the install\r\n")
    with pytest.raises(inst.InstallError):
        inst.revert(d)
    assert (d / "ScopeToolController.m.before_readout").exists()          # nothing is lost


def test_check_reads_only(tmp_path):
    d = _folder(tmp_path)
    before = {p.name: p.read_bytes() for p in d.iterdir()}
    lines = inst.check(d)
    assert {p.name: p.read_bytes() for p in d.iterdir()} == before
    assert any("CRLF" in line for line in lines) and any("absent" in line for line in lines)


def test_main_check_and_scratch_leave_the_target_alone(tmp_path, capsys):
    d = _folder(tmp_path)
    before = {p.name: p.read_bytes() for p in d.iterdir()}
    assert inst.main(["--target", str(d)]) == 0
    assert inst.main(["--target", str(d), "--scratch", "--apply"]) == 0
    assert {p.name: p.read_bytes() for p in d.iterdir()} == before
    out = capsys.readouterr().out
    assert "inserted the hook" in out and "hook line: present" in out


def test_make_patch_is_one_added_line_and_keeps_the_endings():
    text = controller()
    patch = inst.make_patch(text)
    added = [ln for ln in patch.split("\n") if ln.startswith("+") and not ln.startswith("+++")]
    removed = [ln for ln in patch.split("\n") if ln.startswith("-") and not ln.startswith("---")]
    assert len(added) == 1 and not removed
    assert inst.HOOK in added[0] and added[0].endswith("\r")
    assert patch.startswith("--- a/ScopeToolController.m\n+++ b/ScopeToolController.m\n")


@pytest.mark.skipif(not HAVE_PATCH_TOOL, reason="patch(1) is not installed")
@pytest.mark.parametrize("eol", ["\r\n", "\n"])
def test_make_patch_applies_with_patch_and_gives_the_installers_result(tmp_path, eol):
    d = _folder(tmp_path, eol)
    ctl = d / "ScopeToolController.m"
    text = ctl.read_bytes().decode()
    (tmp_path / "hook.patch").write_bytes(inst.make_patch(text).encode())
    subprocess.run(["patch", "-p1", "-i", str(tmp_path / "hook.patch")], cwd=d, check=True, capture_output=True)
    assert ctl.read_bytes().decode() == inst.insert_hook(text)


@pytest.mark.skipif(not REAL.exists(), reason="the lab's NewScopeTool copy is not on this machine")
def test_committed_hook_patch_is_what_the_installer_makes_for_the_real_controller():
    text = REAL.read_bytes().decode("utf-8")
    assert not inst.hook_installed(text), "NewScopeTool/ must stay pristine: only scratch copies get the hook"
    assert PATCH.read_bytes().decode("utf-8") == inst.make_patch(text)


@pytest.mark.skipif(not (REAL.exists() and HAVE_PATCH_TOOL), reason="needs the lab's NewScopeTool copy and patch(1)")
def test_committed_hook_patch_applies_to_the_real_controller_and_matches_the_installer(tmp_path):
    work = tmp_path / "ctl"
    work.mkdir()
    shutil.copy2(REAL, work / "ScopeToolController.m")
    subprocess.run(["patch", "-p1", "-i", str(PATCH)], cwd=work, check=True, capture_output=True)
    patched = (work / "ScopeToolController.m").read_bytes()
    assert patched.decode().count(inst.HOOK) == 1
    assert patched.decode() == inst.insert_hook(REAL.read_bytes().decode())
    changed = [a for a, b in zip(REAL.read_bytes().split(b"\r\n"), patched.split(b"\r\n")) if a != b]
    assert len(patched.split(b"\r\n")) == len(REAL.read_bytes().split(b"\r\n")) + 1 and changed


@pytest.mark.skipif(not REAL.exists(), reason="the lab's NewScopeTool copy is not on this machine")
def test_real_controller_round_trip_on_a_copy(tmp_path):
    d = tmp_path / "NewScopeTool"
    d.mkdir()
    shutil.copy2(REAL, d / "ScopeToolController.m")
    before = (d / "ScopeToolController.m").read_bytes()
    inst.apply(d)
    inst.revert(d)
    assert (d / "ScopeToolController.m").read_bytes() == before
