function run_newscopetool_trial(NST, OUT, REPLAY)
%RUN_NEWSCOPETOOL_TRIAL  HARNESS-ONLY. The lab's NewScopeTool, with the readout installed, run on a machine without its
%   hardware: an emulated PicoScope 3403D, two AWGs and the motor serve one recorded session (Mouse 7). Everything else is
%   the lab's code: SONICATE (start_stop), getDummys, the per-target timer, sonication_data, feval(CONTROLLERNAME), the
%   hook, SaveAll. Run it through scripts/newscopetool_trial.py, which prepares a throwaway copy of NewScopeTool (NST: the
%   readout installed, the trial Controller Script written, and R2026b's colon rule met) and keeps the result.
%     A  six SONICATE presses, one target each; press p's zero-volt bursts are scaled by 1 + 0.25 (p - 1), so every press
%        has its own baseline. Stored doses against the formula on the controller's own columns; pop-up against decider.
%     B  one press over all six targets with a dose stop between the targets' doses: the stopped targets end at the
%        first burst at or above the limit and the press goes on to the next target. Stored doses against Python's.
%     C  the target list is cut from six to four, so SONICATE asks "Number of targets changed" and the controller initialises
%        again: the plain decider is back (line 29), the NMDose* fields of B stay, and one press fires the four targets with no
%        decider writing records and a zero-volt level of half the recording's; then the operator selects the dose decider again
%        (C2) and fires target 3 once more at twice the level. The window must use each firing's own baseline, never B's records.
%     D  the operator presses STOP in the middle of target 2's twentieth burst (a press over targets 1-3), then fires 2 and 3
%        again at another zero-volt level.
%   The controller's SaveAll and check_session_file run on the file after A and, for C, on a second file. Writes OUT/trial.json.
%   REPLAY: matlab/replay_data/replay_mouse07.mat (scripts/export_replay_mat.py). Nothing here is installed on the lab PC.
HERE = fileparts(mfilename('fullpath'));
MAT = fileparts(fileparts(HERE));                         % research/matlab
if exist(OUT, 'dir'), rmdir(OUT, 's'); end
mkdir(OUT); mkdir(fullfile(OUT, 'data'));
res = struct('matlab', version);
setenv('COMPUTERNAME', 'PHS011269');                      % the lab's simulate-mode branch of NewScopeToolStart
addpath(HERE);
addpath(MAT, '-end');                                     % check_session_file
res.statistics_shims = isempty(which('nanmean'));
if res.statistics_shims                                   % Statistics Toolbox functions the lab code calls (nanmean, ...)
    addpath(fullfile(MAT, 'harness_only', 'shims'));
end
cd(NST);
t0 = tic;
NewScopeToolStart;
res.startup_s = toc(t0);
global parameters niscope AWG posx handles EMU %#ok<GVMIS>
addpath(HERE);                                            % the stand-ins ahead of the lab's device folders
w = warning('query', 'ScopeTool_Decider_Dose:off');
res.warnings_after_startup = w.state;
fid1 = fopen(fullfile(OUT, 'awg1_commands.txt'), 'w'); fid2 = fopen(fullfile(OUT, 'awg2_commands.txt'), 'w');

% ---- load the Controller Script, select the dose decider, as matlab/README.md says ------------------------------
load_script_(fid1, fid2);
res.settings = struct('Scope', niscope.Scope, 'SampleRate', niscope.SampleRate, 'NumSamples', niscope.NumSamples, ...
    'ffsize', niscope.ffsize, 'ffttype', niscope.ffttype, 'fftaddwindow', niscope.fftaddwindow, 'f_0', parameters.f_0, ...
    'df', parameters.f(2) - parameters.f(1), 'DummyBursts', parameters.DummyBursts, ...
    'NBurstsForSonication', parameters.NBurstsForSonication, 'NumberOfSubSonications', parameters.NumberOfSubSonications, ...
    'TWOAWG', AWG.TWOAWG, 'AWG1_Hz', AWG.AWG1.Frequency, 'AWG2_Hz', AWG.AWG2.Frequency, 'Cycle', parameters.Cycle);

% ---- the emulated scope's data -------------------------------------------------------------------------------------------
R = load(REPLAY); R = R.R;
df = niscope.freqaxis(2) - niscope.freqaxis(1);
EMU = struct('R', R, 'idx', round(R.f(:) / df) + 1, 'dummy_scale', 1, 'served_dummy', 0, 'served_burst', 0, ...
             'served_beyond', 0, 'motor_commands', 0, 'armed', 0, 'stop_at', [], 'stops', 0, 'dialogs', {{}});
res.recorded_bins_axis_err_hz = max(abs(niscope.freqaxis(EMU.idx) - R.f(:)'));
res.recorded_bins_saved = all(ismember(EMU.idx, parameters.FreqShowij));
r1 = find(abs(parameters.f - R.f(1)) < 1e-6 * df, 1);     % R's first recorded bin, as an index into the controller's band P.f
EMU.floor = median(R.NMPREs(:)) * (0.5 + rand(RandStream('mt19937ar', 'Seed', 7), niscope.ffsize, 1));
src = splitlines(fileread(fullfile(NST, 'ScopeToolController.m')));
calls = find(contains(src, 'MyniScopeReadFFTnew('));
gd = find(startsWith(strtrim(src), 'case ''getDummys'''), 1);
nx = find(startsWith(strtrim(src), 'case ') & (1:numel(src))' > gd, 1);
EMU.dummy_line = calls(calls > gd & calls < nx);
EMU.son_line = calls(calls < gd);
res.scope_call_lines = [EMU.son_line, EMU.dummy_line];
DeliveryPredictorTool('Open');

% ---- A: six presses, one target each, each press with its own zero-volt level -----------------------------------------
nT = parameters.NumberOfSubSonications; nB = parameters.NBurstsForSonication;
scale = 1 + 0.25 * (0:nT - 1);
for p = 1:nT
    EMU.dummy_scale = scale(p);
    set(handles.XYZList, 'Value', p);
    res.A.press(p) = press_(OUT, sprintf('A%d', p));
end
P = parameters;
W = window_(P);
B0 = mean(sum(R.NMPREs(W - r1 + 1, :), 1));               % the window sum of the recorded zero-volt bursts, unscaled
res.A = check_doses_(res.A, P, W, B0 * scale, nT, nB);
St = DeliveryPredictorTool('State');
cols = find(isfinite(P.Sub_Sonication_Index));
res.A.popup_vs_decider = max(abs(St.eng.dose_by_col(cols) - P.NMDose(cols)) ./ P.NMDose(cols));
res.A.records = P.NMDoseBaseline;
res.A.records_rel_err = max(abs(P.NMDoseBaseline - B0 * scale) ./ (B0 * scale));
res.A.text = DeliveryPredictorTool('Text');
% the window the readout used (2 x NMDoseF0 = 2 x AWG1, as in training) against 2 x f_0 (the mean of the two AWGs)
Wm = window_(rmfield(P, 'NMDoseF0'));
res.A.window_centre_hz = [P.f(W(21)), P.f(Wm(21))];
B0m = mean(sum(R.NMPREs(Wm - r1 + 1, :), 1));
d_mean = arrayfun(@(k) formula_(P, Wm, find(P.Sub_Sonication_Index == k), B0m * scale(k)), 1:nT);
res.A.without_nmdosef0 = (d_mean - res.A.final_stored) ./ res.A.final_stored;
c1 = find(P.Sub_Sonication_Index == 1);
py1 = arrayfun(@(i) R.py_dose_by_burst(R.Sub_Sonication_Index == 1 & R.Burst_Number == i), P.Burst_Number(c1));
res.A.target1_vs_python = max(abs(P.NMDose(c1) - py1) ./ py1);   % target 1 (scale 1): Python's replay dose, every burst

% ---- Save, as the controller's SaveAll button does, then check_session_file on that file ------------------------------
res.save_error = '';
try
    res.save_log = evalc('ScopeToolController(''GUI Callback'',''SaveAll'')');
catch ME                                                  % R2026b: the screenshot after the save fails (print with UI controls)
    res.save_error = sprintf('%s (%s at %s line %d)', ME.message, ME.identifier, ME.stack(end).name, ME.stack(end).line);
    if numel(ME.stack) > 1, res.save_error = sprintf('%s (%s at ScopeToolController line %d)', strtok(ME.message, newline), ...
                                                     ME.identifier, ME.stack(find(strcmp({ME.stack.name}, 'ScopeToolController'), 1)).line); end
end
f = dir(fullfile(OUT, 'data', 'data_*.mat'));
res.saved = {f.name};
if ~isempty(f)
    rep = check_session_file(fullfile(f(1).folder, f(1).name), 'Quiet', true);
    res.session_file = rmfield(rep, 'file');
end

% ---- B: one press over all six targets, with a dose stop between the targets' doses -------------------------------
load_script_(fid1, fid2);
EMU.dummy_scale = 1;
dB = zeros(1, nT);
for k = 1:nT, dB(k) = formula_rec_(R, window_(parameters), r1, B0, k, nB); end
s = sort(dB, 'descend');
lim = (s(3) + s(4)) / 2;
parameters.NMmaxDose = lim;
set(handles.XYZList, 'Value', 1:nT);
res.B.limit = lim;
res.B.press = press_(OUT, 'B');
P = parameters;
res.B.targets_run = unique(P.Sub_Sonication_Index(isfinite(P.Sub_Sonication_Index)));
for k = 1:nT
    cols = find(P.Sub_Sonication_Index == k);
    run = arrayfun(@(i) formula_rec_(R, window_(P), r1, B0, k, i), 1:nB);
    stop = find(run >= lim, 1);
    res.B.last_burst(k) = max(P.Burst_Number(cols));
    res.B.expected_last(k) = min([stop, nB]);
    res.B.stop_burst(k) = P.NMDoseStopBurst(k);
    res.B.expected_stop(k) = 0; if ~isempty(stop), res.B.expected_stop(k) = stop; end
end
St = DeliveryPredictorTool('State');
cols = find(isfinite(P.Sub_Sonication_Index));
res.B.popup_vs_decider = max(abs(St.eng.dose_by_col(cols) - P.NMDose(cols)) ./ P.NMDose(cols));
pyB = arrayfun(@(j) R.py_dose_by_burst(R.Sub_Sonication_Index == P.Sub_Sonication_Index(j) & R.Burst_Number == P.Burst_Number(j)), cols);
res.B.stored_vs_python = max(abs(P.NMDose(cols) - pyB) ./ pyB);   % one press, one baseline: Python's training doses
res.B.text = DeliveryPredictorTool('Text');
% information, not a pass/fail: BubbleBeat (the default model) on the levels the lab's own decider computed from the emulated
% scope. Its harmonic band is recorded; the wideband band is partly the emulator's made-up floor, so these terms are not
% Mouse 7's. What it shows: the decider and the window run BubbleBeat on NewScopeTool's own NMCavH2 / NMCavWB.
st = P.NMDoseState(cols);
res.B.bubblebeat = struct('popup_model', St.model, 'decider_model', 'default (BubbleBeat)', ...
    'n_bursts', numel(cols), 'n_with_number', nnz(st == 1), 'n_not_validated', nnz(st == 4), 'n_out_of_range', nnz(st == 5), ...
    'n_level_on', nnz(isfinite(P.NMDoseLevel(cols))), 'n_sync_on', nnz(isfinite(P.NMDoseSync(cols))), ...
    'cavh2_range', [min(P.NMCavH2(cols)), max(P.NMCavH2(cols))], 'cavwb_range', [min(P.NMCavWB(cols)), max(P.NMCavWB(cols))], ...
    'parts', strtrim(res.B.text.parts));
if isfield(P, 'NMDoseModel'), res.B.bubblebeat.decider_model = P.NMDoseModel; end
res.B.ok = isequal(res.B.targets_run, 1:nT) && isequal(res.B.last_burst, res.B.expected_last) && ...
           isequal(res.B.stop_burst, res.B.expected_stop) && res.B.popup_vs_decider <= 1e-12 && res.B.stored_vs_python <= 1e-12;

% ---- C: the target list is cut between presses: SONICATE makes the controller initialise again --------------------------------
% ScopeToolController.m 236-242 asks "Number of targets changed...", then runs Initialize: CONTROLLERNAME goes back to
% ScopeTool_Decider (line 29), and init_sonication_data empties the controller's own arrays and zeroes StartTime but leaves the
% NMDose* fields alone. This follows B: the dose decider was selected, a limit armed (it ended three of the six targets), and
% every target has a record and a stamp.
S0 = get(handles.XYZList, 'String'); xyz0 = posx.xyz;
old = struct('baseline', parameters.NMDoseBaseline, 'stop', parameters.NMDoseStopBurst, 'start', parameters.NMDoseStart);
nC = 4;
set(handles.XYZList, 'String', S0(1:nC), 'Value', 1:nC);
posx.xyz = xyz0(1:nC, :);
EMU.dummy_scale = 0.5; EMU.dialogs = {};
res.C.xyz_rows = [size(xyz0, 1), nC];
res.C.press = press_(OUT, 'C');
P = parameters; W = window_(P);
res.C.decider_after = P.CONTROLLERNAME;
res.C.targets = P.NumberOfSubSonications;
res.C.dialogs = EMU.dialogs;
res.C.limit = P.NMmaxDose;
res.C.old_records_left = isequaln(P.NMDoseBaseline, old.baseline) && isequal(P.NMDoseStopBurst, old.stop) && isequaln(P.NMDoseStart, old.start);
res.C.old_stop_bursts = old.stop;
Sc = DeliveryPredictorTool('State');
res.C.last_burst = zeros(1, nC); res.C.dose_popup = zeros(1, nC); res.C.dose_formula = zeros(1, nC); res.C.dose_if_old_records = zeros(1, nC);
for k = 1:nC
    cols = find(P.Sub_Sonication_Index == k);
    res.C.last_burst(k) = max(P.Burst_Number(cols));
    res.C.dose_popup(k) = dose_update('dose', Sc.eng, k);
    res.C.dose_formula(k) = formula_(P, W, cols, 0.5 * B0);          % this press's baseline
    res.C.dose_if_old_records(k) = formula_(P, W, cols, B0);         % what B's records (baseline B0) would have given
end
res.C.rel_err = max(abs(res.C.dose_popup - res.C.dose_formula) ./ res.C.dose_formula);
res.C.old_records_would_be_off = max(abs(res.C.dose_if_old_records - res.C.dose_formula) ./ res.C.dose_formula);
res.C.past_limit = sum(res.C.dose_popup >= P.NMmaxDose);
T = DeliveryPredictorTool('Text');
res.C.ctrl = T.ctrl; res.C.ctrl_warn = T.ctrl_warn;
res.C.stop_tags_shown = sum(contains(T.table, 'dose stop at burst'));
res.C.table = T.table;
n_before = numel(dir(fullfile(OUT, 'data', 'data_*.mat')));
try, evalc('ScopeToolController(''GUI Callback'',''SaveAll'')'); catch, end   % the screenshot after the save fails on R2026b, as for A
f = dir(fullfile(OUT, 'data', 'data_*.mat'));
res.C.saved_new_file = numel(f) > n_before;
if res.C.saved_new_file
    [~, ix] = max([f.datenum]);
    rep = check_session_file(fullfile(f(ix).folder, f(ix).name), 'Quiet', true);
    res.C.session_file = rmfield(rep, 'file');
end
res.C.ok = isempty(res.C.press.error) && res.C.press.timer_errors == 0 && strcmp(res.C.decider_after, 'ScopeTool_Decider') && ...
           res.C.targets == nC && numel(res.C.dialogs) == 1 && res.C.old_records_left && all(res.C.last_burst == nB) && ...
           res.C.rel_err <= 1e-12 && res.C.ctrl_warn && res.C.stop_tags_shown == 0 && res.C.saved_new_file && ...
           isequal(res.C.session_file.other_decider, 1:nC) && strcmp(res.C.session_file.verdict, 'spectra and settings as in training');

% ---- C2: the operator selects the dose decider again and fires target 3 once more, at twice the level -------------------------
% (target 3 is one B's dose stop ended, at burst 26: that stop burst is still in `parameters`)
parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';
EMU.dummy_scale = 2;
set(handles.XYZList, 'Value', 3);
res.C2.press = press_(OUT, 'C2');
P = parameters;
c3 = find(P.Sub_Sonication_Index == 3); [~, o] = sort(P.Burst_Number(c3)); c3 = c3(o);
run3 = arrayfun(@(j) formula_(P, W, c3(1:j), 2 * B0), 1:numel(c3));
runfull = arrayfun(@(i) formula_rec_(R, W, r1, 2 * B0, 3, i), 1:nB);       % the dose the limit is compared with, at this press's baseline
res.C2.expected_stop = find(runfull >= P.NMmaxDose, 1);                      % the limit is still armed (B's): 26 at B's baseline, later at twice it
res.C2.decider_vs_formula = max(abs(P.NMDose(c3) - run3) ./ run3);
Sc2 = DeliveryPredictorTool('State');
dp = arrayfun(@(k) dose_update('dose', Sc2.eng, k), 1:nC);
want = [res.C.dose_formula(1:2), run3(end), res.C.dose_formula(4)];      % the others keep their own (press C) baseline
res.C2.popup_vs_formula = max(abs(dp - want) ./ want);
res.C2.record_over_B0 = P.NMDoseBaseline(3) / B0;
res.C2.current = arrayfun(@(k) dose_update('current', P, k), 1:nC);
res.C2.stop_bursts = P.NMDoseStopBurst(1:nC);                                % target 1's 44 is B's, still stored and not current
res.C2.last_burst = max(P.Burst_Number(c3));
T2 = DeliveryPredictorTool('Text');
res.C2.ctrl = T2.ctrl; res.C2.stop_tags_shown = sum(contains(T2.table, 'dose stop at burst'));
DeliveryPredictorTool('Reset'); DeliveryPredictorTool('Update');         % what a reopened window can still say
Sr = DeliveryPredictorTool('State');
res.C2.after_reset = arrayfun(@(k) dose_update('dose', Sr.eng, k), 1:nC);
res.C2.ok = isempty(res.C2.press.error) && res.C2.press.timer_errors == 0 && ~isempty(res.C2.expected_stop) && ...
            res.C2.last_burst == res.C2.expected_stop && P.NMDoseStopBurst(3) == res.C2.expected_stop && ...
            res.C2.decider_vs_formula <= 1e-12 && res.C2.popup_vs_formula <= 1e-12 && abs(res.C2.record_over_B0 - 2) <= 1e-12 && ...
            isequal(res.C2.current, [false false true false]) && P.NMDoseStopBurst(1) == 44 && res.C2.stop_tags_shown == 1 && ...
            abs(res.C2.after_reset(3) - run3(end)) <= 1e-12 * run3(end) && all(isnan(res.C2.after_reset(1:2)));

% ---- D: STOP in the middle of a target, then the target is fired again -----------------------------------------------------------
load_script_(fid1, fid2);                                  % a fresh session: the script's own Initialize, the dose decider selected
res.D.list_rows_after_script = [numel(get(handles.XYZList, 'String')), size(posx.xyz, 1), parameters.NumberOfSubSonications];
if res.D.list_rows_after_script(1) ~= numel(S0)
    set(handles.XYZList, 'String', S0); posx.xyz = xyz0;
end
nD = parameters.NumberOfSubSonications;
EMU.dummy_scale = 1; EMU.stop_at = [2 20];
parameters.NMmaxDose = inf;
set(handles.XYZList, 'Value', 1:3);
res.D.press1 = press_(OUT, 'D1');
P = parameters; W = window_(P);
res.D.stop_pressed = EMU.stops;
res.D.status_after_stop = P.status;                         % -1 while the timer stops, then stop_sonication_data sets 0
res.D.stop_flag_after_stop = niscope.STOP;
res.D.bursts_after_stop = arrayfun(@(k) nnz(P.Sub_Sonication_Index == k), 1:3);
res.D.last_burst_after_stop = arrayfun(@(k) max([0 P.Burst_Number(P.Sub_Sonication_Index == k)]), 1:3);
Sd = DeliveryPredictorTool('State');
d1 = arrayfun(@(k) dose_update('dose', Sd.eng, k), 1:2);
want1 = arrayfun(@(k) formula_(P, W, find(P.Sub_Sonication_Index == k), B0), 1:2);
res.D.popup_vs_formula_after_stop = max(abs(d1 - want1) ./ want1);
EMU.dummy_scale = 1.5;
set(handles.XYZList, 'Value', 2:3);
res.D.press2 = press_(OUT, 'D2');
P = parameters;
Sd2 = DeliveryPredictorTool('State');
exp_base = [B0, 1.5 * B0, 1.5 * B0];
res.D.bursts = arrayfun(@(k) nnz(P.Sub_Sonication_Index == k), 1:3);
res.D.decider_vs_formula = 0; res.D.popup_vs_formula = 0;
for k = 1:3
    ck = find(P.Sub_Sonication_Index == k); [~, o] = sort(P.Burst_Number(ck)); ck = ck(o);
    runk = arrayfun(@(j) formula_(P, W, ck(1:j), exp_base(k)), 1:numel(ck));
    res.D.decider_vs_formula = max(res.D.decider_vs_formula, max(abs(P.NMDose(ck) - runk) ./ runk));
    res.D.popup_vs_formula = max(res.D.popup_vs_formula, abs(dose_update('dose', Sd2.eng, k) - runk(end)) / runk(end));
end
res.D.records_over_B0 = P.NMDoseBaseline(1:3) / B0;
res.D.current = arrayfun(@(k) dose_update('current', P, k), 1:3);
res.D.stop_flag_after_refire = niscope.STOP;
res.D.ok = isempty(res.D.press1.error) && isempty(res.D.press2.error) && res.D.press1.timer_errors == 0 && res.D.press2.timer_errors == 0 && ...
           res.D.stop_pressed == 1 && res.D.stop_flag_after_stop == 1 && ...
           isequal(res.D.bursts_after_stop, [nB 19 0]) && isequal(res.D.last_burst_after_stop, [nB 19 0]) && ...
           res.D.popup_vs_formula_after_stop <= 1e-12 && isequal(res.D.bursts, [nB nB nB]) && ...
           res.D.decider_vs_formula <= 1e-12 && res.D.popup_vs_formula <= 1e-12 && ...
           max(abs(res.D.records_over_B0 - [1 1.5 1.5])) <= 1e-12 && all(res.D.current) && res.D.stop_flag_after_refire == 0;

res.emulator = rmfield(EMU, {'R', 'idx', 'floor'});
Sm = DeliveryPredictorTool('State');
res.models_sha256 = Sm.sha256;
t = DeliveryPredictorTool('Timing');
res.popup_update_ms = 1e3 * [median(t), max(t)];
fclose(fid1); fclose(fid2);
fid = fopen(fullfile(OUT, 'trial.json'), 'w'); fwrite(fid, jsonencode(res, 'PrettyPrint', true)); fclose(fid);
fprintf('\nTRIAL DONE: A ok %d | B ok %d | C ok %d | C2 ok %d | D ok %d | session file: %s\n', res.A.ok, res.B.ok, res.C.ok, res.C2.ok, res.D.ok, res.session_file.verdict);
end

% ================================================================================================
function load_script_(fid1, fid2)
% The trial Controller Script (the lab's ScriptTemplate_H3.m, changes listed at its top), then the devices, then the
% decider selected as ScopeTool_Decider_Dose.m's header says.
global parameters niscope AWG handles posx %#ok<GVMIS>
niscope.Scope = 'niScope simulate';                       % as start-up left it, while the script configures the scope
% the 2XD computer (DIMJ569L84): two AWGs. Its TwoAWG('Initialize') (Devices/Keysight 2CH AWG USB) builds AWG1 and AWG2
% this way; the simulate folder's TwoAWG returns first. One AWG cannot sonicate: error('NATHAN NEEDS TO CODE THIS').
AWG.TWOAWG = 1;
if ~isfield(AWG, 'AWG1'), AWG.curAWG = 1; AWG.AWG1 = AWG; AWG.AWG2 = AWG; end
ScriptTemplate_H3_trial;
global parameters niscope AWG handles posx %#ok<GVMIS,REDEFGG> re-linked after the script's `clear global parameters`
AWG.TWOAWG = 1;
handles.obj = fid1; handles.obj1 = fid1; handles.obj2 = fid2;   % the AWGs' SCPI commands go to two text files
if ~isfield(handles, 'Scopeobj'), handles.Scopeobj = []; end
niscope.Scope = 'PicoScope3403Dn';                        % the lab PCs' scope: the controller also arms it before each read
if ~isfield(posx, 'obj'), posx.obj = []; end
if ~isfield(posx, 'scale') || isempty(posx.scale), posx.scale = 400 / 2.54; end
if ~isfield(posx, 'speed') || isempty(posx.speed), posx.speed = 2000; end
if ~isfield(posx, 'M123') || numel(posx.M123) < 3, posx.M123 = [0 0 0]; end
parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';     % after the script, as the decider's header says
parameters.NMmaxDose = inf;
parameters.NMDoseF0 = AWG.AWG1.Frequency;                 % the decider header's line for two-AWG set-ups
ScopeTool_Decider_Dose;                                   % the warm-up call
end

function r = press_(OUT, tag)
% One SONICATE press. The controller prints every dummy burst's outputs (no semicolon on the read in getDummys), so the
% command window goes to a file (diary: it also takes what the timer's callbacks print).
t0 = tic; r = struct('tag', tag, 'error', '', 's', NaN, 'timer_errors', 0, 'dose_lines', 0);
f = fullfile(OUT, ['press_' tag '.log']);
diary(f); diary on
try
    ScopeToolController('start_stop');
catch ME
    r.error = sprintf('%s (%s)', ME.message, ME.identifier);
    for q = 1:numel(ME.stack), fprintf('    at %s line %d\n', ME.stack(q).name, ME.stack(q).line); end
end
diary off
r.s = toc(t0);
txt = fileread(f);
r.timer_errors = numel(strfind(txt, 'ERRORtimer2')) + numel(strfind(txt, 'Error while evaluating'));
r.dose_lines = numel(regexp(txt, '^Dose ', 'lineanchors'));
fprintf('press %s: %.1f s, error [%s], timer errors %d, dose lines %d\n', tag, r.s, r.error, r.timer_errors, r.dose_lines);
end

function W = window_(P)
[~, i0] = min(abs(P.f(:) - 2 * dose_update('f0', P)));
W = (i0 - 20):(i0 + 20);
end

function d = formula_(P, W, cols, B)
% dose = (5 + sum of the window sums / B) / 1e4 over the given columns of the controller's NMs
d = (5 + sum(sum(P.NMs(W, cols), 1)) / B) / 1e4;
end

function d = formula_rec_(R, W, r1, B, k, i)
% the same over bursts 1..i of target k of the recording (W indexes the controller's band; R's rows start at its bin r1)
j = R.Sub_Sonication_Index == k & R.Burst_Number <= i;
d = (5 + sum(sum(R.NMs(W - r1 + 1, j), 1)) / B) / 1e4;
end

function A = check_doses_(A, P, W, Bk, nT, nB)
A.max_rel_err = 0; A.final_expected = nan(1, nT); A.final_stored = nan(1, nT); A.bursts = zeros(1, nT);
for k = 1:nT
    cols = find(P.Sub_Sonication_Index == k);
    [~, o] = sort(P.Burst_Number(cols)); cols = cols(o);
    A.bursts(k) = numel(cols);
    for j = 1:numel(cols)
        e = formula_(P, W, cols(1:j), Bk(k));
        A.max_rel_err = max(A.max_rel_err, abs(P.NMDose(cols(j)) - e) / e);
    end
    A.final_expected(k) = formula_(P, W, cols, Bk(k));
    A.final_stored(k) = P.NMDose(cols(end));
end
A.ok = all(A.bursts == nB) && A.max_rel_err <= 1e-12 && all(cellfun(@isempty, {A.press.error})) && all([A.press.timer_errors] == 0);
end
