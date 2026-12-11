"""The MATLAB side of the delivery readout (``matlab/``): source rules that need no MATLAB, and an opt-in MATLAB run.

The source rules are the read-only contract of ``integration-spec.md`` section 6, as far as text can show it:
the tool assigns to no controller global, takes no focus, opens no dialog and waits for nothing. The behavioural
proof (globals compared with ``isequaln`` before and after every call, ``gcf`` unchanged, timing) is
``matlab/run_checks.m``; ``FUS_TEST_MATLAB=1 pytest tests/test_matlab_readout.py`` runs it (about 20 s, needs MATLAB and the
replay files from ``scripts/export_replay_mat.py``). Its committed output is checked by ``test_delivery_models_parity.py``.
"""

import glob
import importlib.util
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MAT = ROOT / "matlab"
TOOL_FILES = ["DeliveryPredictorTool.m", "dose_update.m", "predict_delivery_core.m", "delivery_guard.m", "delivery_text.m",
              "load_delivery_models.m", "check_session_file.m", "bubble_update.m", "predict_bubble_core.m", "export_training_rows.m"]
DECIDER = "ScopeTool_Decider_Dose.m"
DECIDER_MAY_WRITE = {"NMDose", "NMDeliveryQ", "NMDoseState", "NMDoseStopBurst", "NMDoseBaseline", "NMDoseBaselineN",
                     "NMDoseStart", "NMDoseInfo", "NMDoseLevel", "NMDoseSync", "status"}
GLOBALS = ["parameters", "reviewparameters", "niscope", "AWG", "posx", "handles", "graphics", "timers"]

# what the tool must never do on the lab PC: take focus, open a dialog, block the timer, or reach outside its own state
FORBIDDEN = [
    r"\bgcf\b", r"\bgca\b", r"\bgco\b", r"\bdrawnow\b", r"\buiwait\b", r"\bwaitfor\b", r"\bpause\b", r"\bkeyboard\b",
    r"\binput\s*\(", r"\b(questdlg|errordlg|warndlg|msgbox|inputdlg|uigetfile|uiputfile|uigetdir|uiconfirm|helpdlg|listdlg)\b",
    r"\bclc\b", r"\bclear\b", r"\bclose\s+all\b", r"\bclosereq\b", r"\b(evalin|assignin|evalc|eval)\b",
    r"\bfigure\s*\(\s*(?!')[A-Za-z_]", r"\baxes\s*\(\s*(?!')[A-Za-z_]",      # figure(h) / axes(h) make a window current
    r"\bset\s*\(\s*(0|groot)\b", r"\btimerfind", r"\bstop\s*\(", r"\bdelete\s*\(\s*timer",
]


def strip(src: str) -> str:
    """MATLAB source without comments and string contents (a ``'`` after a name, ``)``, ``]``, ``}`` or ``.`` is a transpose)."""
    out, i, n = [], 0, len(src)
    prev = ""
    while i < n:
        ch = src[i]
        if ch == "%" or src.startswith("...", i):          # a comment, or a line continuation (the rest of the line is a comment)
            while i < n and src[i] != "\n":
                i += 1
            if ch == ".":
                prev = " "                               # the next line starts fresh: a quote there opens a string
            continue
        if ch == "'" and not re.match(r"[\w)\]}.']", prev or " "):
            j = i + 1
            while j < n and src[j] != "\n":
                if src[j] == "'":
                    if j + 1 < n and src[j + 1] == "'":
                        j += 2
                        continue
                    break
                j += 1
            out.append("''")
            prev = "'"
            i = j + 1
            continue
        if ch == '"':
            j = src.find('"', i + 1)
            j = n - 1 if j < 0 else j
            out.append('""')
            prev = '"'
            i = j + 1
            continue
        out.append(ch)
        if not ch.isspace():
            prev = ch
        i += 1
    return "".join(out)


@pytest.mark.parametrize("name", TOOL_FILES)
def test_the_tool_does_nothing_that_could_disturb_the_controller(name):
    code = strip((MAT / name).read_text())
    for pat in FORBIDDEN:
        hit = re.search(pat, code)
        assert not hit, f"{name}: forbidden construct {pat!r} at {code[: hit.start()].count(chr(10)) + 1}: {hit.group(0)!r}"


@pytest.mark.parametrize("name", TOOL_FILES)
def test_no_assignment_to_a_controller_global(name):
    code = strip((MAT / name).read_text())
    for g in GLOBALS:
        for m in re.finditer(rf"^[ \t]*{g}\b[^\n=]*?(?<![=~<>])=(?!=)", code, flags=re.M):
            pytest.fail(f"{name}: assigns to the controller's `{g}` at line {code[: m.start()].count(chr(10)) + 1}")
        assert not re.search(rf"\b(set|setfield|delete|assignin)\s*\(\s*{g}\b", code), f"{name}: writes through `{g}`"


def test_only_the_tool_declares_globals_and_only_parameters():
    for name in TOOL_FILES:
        decls = re.findall(r"^[ \t]*global\b([^\n%]*)", strip((MAT / name).read_text()), flags=re.M)
        names = {w for d in decls for w in d.split()}
        assert names <= {"parameters"}, (name, names)
        if name != "DeliveryPredictorTool.m":
            assert not names, f"{name} should be a pure function of its arguments"


def test_update_is_wrapped_so_that_an_error_disables_the_tool_instead_of_reaching_the_caller():
    src = (MAT / "DeliveryPredictorTool.m").read_text()
    update = src[src.index("case 'update'"): src.index("case 'open'")]
    assert "try" in update and "catch ME" in update and "fail_(" in update


def _installer():
    spec = importlib.util.spec_from_file_location("install_readout", ROOT / "scripts/install_newscopetool_readout.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_the_hook_text_in_the_tool_help_is_the_one_the_installer_inserts():
    inst = _installer()
    assert inst.HOOK in (MAT / "DeliveryPredictorTool.m").read_text()
    assert inst.HOOK in (MAT / "hook.patch").read_text()


def test_the_decider_does_nothing_that_could_disturb_the_controller():
    code = strip((MAT / DECIDER).read_text())
    for pat in FORBIDDEN:
        hit = re.search(pat, code)
        assert not hit, f"{DECIDER}: forbidden construct {pat!r} at {code[: hit.start()].count(chr(10)) + 1}: {hit.group(0)!r}"
    for g in GLOBALS:
        if g != "parameters":
            assert not re.search(rf"\b{g}\b", code), f"{DECIDER} touches `{g}`"
    decls = re.findall(r"^[ \t]*global\b([^\n%]*)", code, flags=re.M)
    assert {w for d in decls for w in d.split()} == {"parameters"}


def test_the_decider_writes_only_its_own_fields_and_status():
    """The one place the dose layer writes into the controller's struct: NMDose* fields, and `status` for the opt-in stop."""
    code = strip((MAT / DECIDER).read_text())
    written = set(re.findall(r"^[ \t]*parameters\.(\w+)[^\n=]*?(?<![=~<>])=(?!=)", code, flags=re.M))
    assert written and written <= DECIDER_MAY_WRITE, written - DECIDER_MAY_WRITE
    assert not re.search(r"^[ \t]*parameters\s*=", code, flags=re.M), "whole-struct assignment"
    assert not re.search(r"\b(rmfield|setfield)\s*\(\s*parameters\b", code)
    assert "status" in written and "NMDose" in written


def test_the_decider_returns_the_base_voltage_unless_the_stop_sets_it_to_zero():
    src = (MAT / DECIDER).read_text()
    code = strip(src)
    main = code[: code.index("function S = init_")]
    # the lab's decider is called first, with the controller's own two arguments, and its answer is what is returned
    assert re.search(r"newVoltage\s*=\s*feval\(\s*base\s*,\s*bigindx\s*,\s*curindx\s*\)", main)
    assert main.index("feval(") < main.index("dose_stage_(")
    assigns = re.findall(r"\bnewVoltage\b\s*=", main) + re.findall(r"\[\s*newVoltage\s*,\s*S\s*\]\s*=", main)
    assert len(assigns) == 4, assigns            # the function line, the warm-up ([]), feval, and the stage's return
    # inside the stage the voltage is assigned exactly once, to 0, in the stop branch
    a = code.index("function [v, S] = dose_stage_")
    stage = code[a: code.index("\nfunction ", a + 1)]
    vs = re.findall(r"^[ \t]*v\s*=\s*([^;\n]+);", stage, flags=re.M)
    assert vs == ["0"], vs
    stop = stage[stage.index("d >= lim"):]
    assert re.search(r"v\s*=\s*0", stop[:200])
    # an error in the dose part must be caught, and must leave newVoltage as the base decider returned it
    assert "catch ME" in main and "S.disabled = true" in main


def test_the_decider_stop_is_off_unless_a_positive_number_is_set():
    src = (MAT / DECIDER).read_text()
    lim = src[src.index("function [lim, note] = limit_"):]
    assert "lim = Inf" in lim and "x > 0" in lim and "isfinite(x)" in lim


def test_the_decider_has_a_warmup_entry_and_a_help_text_that_says_it_is_unvalidated():
    src = (MAT / DECIDER).read_text()
    assert "nargin == 0" in src
    assert "unvalidated" in src and "never run on a live" in src


def test_every_matlab_file_has_a_help_header():
    for f in list(MAT.glob("*.m")) + list(MAT.glob("harness_only/**/*.m")):
        first = f.read_text().splitlines()[:3]
        assert any(line.lstrip().startswith("%") for line in first), f"{f.name}: no help comment under the function line"


def test_strip_handles_transposes_comments_and_strings():
    src = "x = a' * b'; s = 'it''s %not a comment'; % real comment gcf\ny = \"dq gcf\";\n"
    out = strip(src)
    assert "gcf" not in out and "a'" in out and "it" not in out


def test_strip_handles_a_string_that_starts_after_a_line_continuation():
    src = "warning('id', ['first part ' ...\n        'then clear gcf'], x);\nz = a';\n"
    out = strip(src)
    assert "clear" not in out and "gcf" not in out and "a'" in out


# ----------------------------------------------------------------------------------------------------------------------
# opt-in: run MATLAB itself


def _matlab():
    exe = os.environ.get("MATLAB_BIN") or shutil.which("matlab")
    if not exe:
        found = sorted(glob.glob("/Applications/MATLAB_*.app/bin/matlab"))
        exe = found[-1] if found else None
    return exe


RUN = os.environ.get("FUS_TEST_MATLAB") == "1"
HAVE_REPLAY = len(list((MAT / "replay_data").glob("replay_mouse*.mat"))) == 8 if (MAT / "replay_data").exists() else False


@pytest.mark.skipif(not (RUN and _matlab() and HAVE_REPLAY), reason="set FUS_TEST_MATLAB=1 (needs MATLAB and matlab/replay_data/)")
def test_run_checks_passes_in_matlab(tmp_path):
    out = tmp_path / "matlab_checks.json"
    cmd = f"cd('{MAT}'); run_checks('{out}');"
    r = subprocess.run([_matlab(), "-batch", cmd], capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-1000:]
    c = json.loads(out.read_text())
    assert c["all_pass"] and all(k["ok"] for k in c["checks"])


REAL = ROOT / "NewScopeTool" / "ScopeToolController.m"


@pytest.mark.skipif(not (RUN and _matlab() and REAL.exists()), reason="set FUS_TEST_MATLAB=1 (needs MATLAB and the lab's NewScopeTool copy)")
def test_the_hook_adds_no_code_analyzer_message_to_the_controller(tmp_path):
    inst = _installer()
    a, b = tmp_path / "orig", tmp_path / "patched"
    a.mkdir()
    b.mkdir()
    shutil.copy2(REAL, a / "ScopeToolController.m")
    shutil.copy2(REAL, b / "ScopeToolController.m")
    inst.apply(b)
    hook_line = inst.find_anchor(REAL.read_bytes().decode()) + 1
    script = (
        f"o = checkcode('{a / 'ScopeToolController.m'}','-id','-struct'); p = checkcode('{b / 'ScopeToolController.m'}','-id','-struct');"
        f"k = @(m, s) sort(arrayfun(@(x) sprintf('%d|%s|%s', x.line + s*(x.line > {hook_line}), x.id, regexprep(x.message,'\\d+','#')), m, 'UniformOutput', false));"
        "fprintf('RESULT %d %d %d\\n', numel(o), numel(p), isequal(k(o,1), k(p,0)));"
    )
    r = subprocess.run([_matlab(), "-batch", script], capture_output=True, text=True, timeout=300)
    line = [ln for ln in r.stdout.splitlines() if ln.startswith("RESULT")]
    assert line, r.stdout[-2000:] + r.stderr[-1000:]
    n_old, n_new, same = map(int, line[0].split()[1:])
    assert n_old == n_new and same == 1
