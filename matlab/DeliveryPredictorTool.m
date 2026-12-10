function varargout = DeliveryPredictorTool(action, varargin)
%DELIVERYPREDICTORTOOL  Read-only delivery readout for the lab's NewScopeTool: dose so far and "if stopped now".
%
%   Hook (one line in ScopeToolController.m, after the live-plot block of the burst loop; see hook.patch):
%       try DeliveryPredictorTool('Update'); catch; end
%
%   DeliveryPredictorTool('Update')                 read `parameters`, update the dose engine, redraw if the window is open
%   DeliveryPredictorTool('Open' [,'Visible','off']) open the window (the engine keeps running while it is closed)
%   DeliveryPredictorTool('Close')                  close the window; the session is kept, a reopened window backfills
%   DeliveryPredictorTool('Reset')                  forget the session (the models file stays loaded)
%   DeliveryPredictorTool('SetModel', 'M3a'|'M2')   switch the model
%   DeliveryPredictorTool('SetReference', ssn)      relative readout against a finished target (0: off, the default;
%                                                   also the window's "Reference" menu)
%   DeliveryPredictorTool('Export' [,path])         write the session to CSV (no dialog: a dialog would block the timer);
%                                                   default folder parameters.workingdirectory if it exists, else pwd
%   DeliveryPredictorTool('Disable') / ('Enable')   turn the hook into a no-op / back on
%   DeliveryPredictorTool('Init' ,'ModelsFile', f)  (re)load the models file (default: delivery_models.json next to this file)
%   S = DeliveryPredictorTool('State')              copy of the internal state (tests)
%   T = DeliveryPredictorTool('Text')               every string the window shows (tests)
%   t = DeliveryPredictorTool('Timing')             seconds each Update took (the last 50,000)
%
%   READ-ONLY. Declares `global parameters` and only reads it; assigns to no global; draws only through explicit
%   handles (no gcf, gca, figure(h), drawnow, dialogs or waits). Any error disables the tool with a message and the
%   sonication carries on. Models: delivery_models.json (scripts/export_delivery_models.py), dose-only, tested on
%   2 mice. The numbers are not a controller input and are not validated beyond that: see 'Model info / limits'.
%   Spec: docs/newscopetool-integration/integration-spec.md.

persistent S tbuf tn
if nargin < 1, action = 'Open'; end
if isempty(S)
    S = init_(fullfile(fileparts(mfilename('fullpath')), 'delivery_models.json'));
    tbuf = nan(1, 50000);
    tn = 0;
end
varargout = {};
switch lower(action)
    case 'update'
        if ~S.enabled || S.disabled, return; end
        t0 = tic;
        try
            S = update_(S);
        catch ME
            S = fail_(S, ME);
        end
        tn = tn + 1;
        if tn > numel(tbuf), tn = 1; end
        tbuf(tn) = toc(t0);
    case 'open'
        opt = struct('Visible', 'on');
        for k = 1:2:numel(varargin), opt.(varargin{k}) = varargin{k+1}; end
        if isempty(S.models)
            fprintf('DeliveryPredictorTool: %s\n', S.msg);
        else
            if ~(S.window_open && ishghandle(S.H.fig))
                S.H = build_window_(S, opt.Visible);
                S.window_open = true;
                warm_try_(S);
            end
            S = safe_redraw_(S);
        end
    case 'close'
        if S.window_open, delete_fig_(S); end
        S.H = struct('fig', []);
        S.window_open = false;
    case 'reset'
        S.eng = dose_update('new');                       % rebuilt at the next Update, from the columns and the baselines
        S.cur_ssn = NaN; S.cur_burst = NaN; S.since = 0; S.events_at = {}; S.export_note = '';
        S = safe_redraw_(S);
    case 'setmodel'
        if ~isempty(S.models) && isfield(S.models.models, varargin{1})
            S.model = varargin{1};
            S = safe_redraw_(S);
        end
    case 'setmodelindex'
        if ~isempty(S.models)
            names = fieldnames(S.models.models);
            S.model = names{varargin{1}};
            S = safe_redraw_(S);
        end
    case 'setreference'
        S.ref_ssn = varargin{1};
        S = safe_redraw_(S);
    case 'toggleinfo'
        S.show_info = ~S.show_info;
        S = safe_redraw_(S);
    case 'label'
        S.label = varargin{1};
        S = safe_redraw_(S);
    case 'export'
        path = '';
        if ~isempty(varargin), path = varargin{1}; end
        if isempty(S.models), error('DeliveryPredictorTool:export', 'nothing to export: %s', S.msg); end
        [S, path] = export_(S, path);
        S.export_note = path;
        S = safe_redraw_(S);
        varargout{1} = path;
    case 'disable'
        S.enabled = false;
    case 'enable'
        S.enabled = true;
    case 'init'
        file = fullfile(fileparts(mfilename('fullpath')), 'delivery_models.json');
        for k = 1:2:numel(varargin)
            if strcmpi(varargin{k}, 'ModelsFile'), file = varargin{k+1}; end
        end
        wasopen = S.window_open;
        if wasopen, delete_fig_(S); end
        S = init_(file);
        tn = 0;
    case 'state'
        varargout{1} = S;
    case 'text'
        varargout{1} = compose_(S, read_p_());
    case 'timing'
        n = min(tn, numel(tbuf));
        varargout{1} = tbuf(1:n);
    otherwise
        error('DeliveryPredictorTool:action', 'unknown action %s', action);
end
end

% ================================================================================================
% state
% ================================================================================================
function S = init_(file)
S = struct('enabled', true, 'disabled', false, 'msg', '', 'models', [], 'sha256', '', 'file', file, ...
           'model', 'M3a', 'label', 'Live', 'eng', dose_update('new'), 'cur_ssn', NaN, 'cur_burst', NaN, ...
           'ref_ssn', 0, 'export_note', '', 'show_info', false, 'since', 0, 'redraw_every', 5, 'events_at', {{}}, ...
           'last_event_count', zeros(1, 0), 'window_open', false, 'H', struct('fig', []));
[m, msg, sha] = load_delivery_models(file);
if isempty(m)
    S.disabled = true;
    S.msg = ['models file: ' msg];
    return
end
S.models = m;
S.sha256 = sha;
names = fieldnames(m.models);
if ~any(strcmp(names, S.model)), S.model = names{1}; end
try
    Pw = fake_p_();                                   % pay MATLAB's first-call costs now, not in the burst loop
    Sw = S;
    Sw.eng = dose_update('step', dose_update('new'), Pw, 3);
    Sw.cur_ssn = 1; Sw.cur_burst = 3;
    compose_(Sw, Pw);
    predict_delivery_core(m, S.model, [0.5 1 2], 1);
    predict_delivery_core(m, S.model, 1, 0.8);
catch
end
end

function P = fake_p_()
% a few bursts of made-up data, only to exercise the code paths once
f = 1.6e6 + 19.0735 * (0:99)';
P = struct('NMs', ones(100, 6), 'NMPREs', ones(100, 5), 'NMpresonication_N', 5, 'f', f, 'f_0', f(50) / 2, ...
           'Sub_Sonication_Index', [1 1 1 NaN NaN NaN], 'Burst_Number', [1 2 3 NaN NaN NaN], 'bigindex', 3, ...
           'NUMWBevents', 0, 'NBurstsForSonication', 6, 'NumberOfSubSonications', 1);
end

function delete_fig_(S)
try
    delete(S.H.fig);
catch
end
end

function warm_try_(S)
try
    warm_graphics_(S);
catch
end
end

function warm_graphics_(S)
% one redraw of a made-up target through every graphics path, so the first real one is not the slow one
Pw = fake_p_();
Sw = S;
Sw.eng = dose_update('step', dose_update('new'), Pw, 3);
Sw.eng.dose_by_col = [0.5 0.8 1.2];
Sw.cur_ssn = 1; Sw.cur_burst = 3; Sw.events_at = {2};
redraw_(Sw, Pw);
end

function P = read_p_()
global parameters %#ok<GVMIS>   read-only
P = parameters;
end

function S = fail_(S, ME)
S.disabled = true;
S.msg = sprintf('%s (%s)', ME.message, ME.identifier);
try
    if S.window_open && ishghandle(S.H.fig)
        set(S.H.status, 'String', ['Readout disabled: ' S.msg], 'ForegroundColor', [0.7 0 0.1]);
    end
catch
end
end

function S = safe_redraw_(S)
try
    if S.window_open && ishghandle(S.H.fig)
        redraw_(S, read_p_());
    end
catch ME
    S = fail_(S, ME);
end
end

% ================================================================================================
% one burst
% ================================================================================================
function S = update_(S)
global parameters %#ok<GVMIS>   read-only
P = parameters;
if ~isstruct(P) || ~isfield(P, 'bigindex') || ~isfield(P, 'NMs') || isempty(P.NMs), return; end
big = P.bigindex;
if ~isscalar(big) || ~isfinite(big), return; end
big = max(floor(big), 0);
S.eng = dose_update('step', S.eng, P, big);
changed = false;
if big >= 1 && big <= numel(P.Sub_Sonication_Index)
    ssn = P.Sub_Sonication_Index(big);
    if isfinite(ssn) && ssn >= 1
        ssn = round(ssn);
        changed = ssn ~= S.cur_ssn;
        S.cur_ssn = ssn;
        S.cur_burst = P.Burst_Number(big);
        S = note_events_(S, P, ssn);
    end
end
if S.window_open
    if ~ishghandle(S.H.fig)
        S.window_open = false;
    else
        S.since = S.since + 1;
        if changed || S.since >= S.redraw_every
            redraw_(S, P);
            S.since = 0;
        end
    end
end
end

function S = note_events_(S, P, ssn)
% Remember the burst at which the controller's crossing counter went up, for the trajectory ticks.
if ~isfield(P, 'NUMWBevents') || ssn > numel(P.NUMWBevents), return; end
if numel(S.last_event_count) < ssn, S.last_event_count(end+1:ssn) = 0; end
if numel(S.events_at) < ssn, S.events_at(end+1:ssn) = {zeros(1, 0)}; end
c = P.NUMWBevents(ssn);
if c > S.last_event_count(ssn)
    S.events_at{ssn}(end+1) = S.cur_burst;
elseif c < S.last_event_count(ssn)
    S.events_at{ssn} = zeros(1, 0);
end
S.last_event_count(ssn) = c;
end

% ================================================================================================
% what the window says (a pure function of the state and `parameters`)
% ================================================================================================
function T = compose_(S, P)
T = struct('title', '', 'badge', '', 'settings', '', 'events', '', 'target', '', 'dose', '', 'pred', '', ...
           'rel', '', 'table', {{}}, 'status', '', 'guard', {{}}, 'ssn', NaN, 'dose_value', NaN, ...
           'q', nan(1, 5), 'pstatus', 'no_dose', 'info', {{}}, 'ctrl', '', 'ctrl_warn', false, 'ctrl_armed', false);
if isempty(S.models)
    T.title = 'Delivery readout - DISABLED';
    T.status = S.msg;
    return
end
info = S.models.models.(S.model);
T.title = sprintf('Delivery readout   [%s]   dose-only | AAV9 | 837 kHz', S.label);
T.badge = info.badge;
T.info = info_lines_(S);
if S.disabled
    T.status = ['Readout disabled: ' S.msg];
    T.settings = 'Settings check: --';
    T.events = 'Safety events this target: --';
    T.target = 'CURRENT TARGET   --';
    T.dose = '   Dose so far:      --';
    T.pred = '   If stopped now:   --';
    return
end
if ~isstruct(P) || ~isfield(P, 'f') || isnan(S.cur_ssn)
    T.settings = 'Settings check: --';
    T.events = 'Safety events this target: --';
    T.target = 'CURRENT TARGET   waiting for the first burst';
    T.dose = '   Dose so far:      --';
    T.pred = '   If stopped now:   --';
    T.table = table_lines_(S, P, 0);
    T.status = status_(S);
    return
end
ssn = S.cur_ssn;
probs = problems_(S, P);
T.guard = probs;
df = P.f(2) - P.f(1);
if isempty(probs)
    [~, nbk] = dose_update('baseline', S.eng, ssn);
    if nbk == 0, nbk = S.eng.n_baseline; end
    f0w = dose_update('f0', P);
    T.settings = sprintf('Settings check: OK   (f0 %.0f kHz%s | df %.2f Hz | %d baseline bursts)', f0w / 1e3, ...
                         tern_(f0w ~= P.f_0, sprintf(', window at 2 x NMDoseF0 = 2 x %.1f Hz', f0w), ''), df, nbk);
else
    T.settings = ['Settings check: NOT VALIDATED - ' strjoin(probs, '; ')];
end
ev = 0;
if isfield(P, 'NUMWBevents') && ssn <= numel(P.NUMWBevents), ev = P.NUMWBevents(ssn); end
[d, n, k] = dose_update('dose', S.eng, ssn);
skipped = '';
if k > 0, skipped = sprintf('   |   %d bursts skipped (bad data)', k); end
T.events = sprintf('Safety events this target: %d   (wideband / ultra / sub crossings)%s', ev, skipped);
nb = '';
if isfield(P, 'NBurstsForSonication') && isscalar(P.NBurstsForSonication), nb = sprintf(' / %d', P.NBurstsForSonication); end
T.target = sprintf('CURRENT TARGET   SSN %d | burst %d%s', ssn, S.cur_burst, nb);
if isfinite(d), T.dose = sprintf('   Dose so far:      %.2f', d); else, T.dose = '   Dose so far:      --'; end
p = predict_delivery_core(S.models, S.model, d);
T.ssn = ssn; T.dose_value = d; T.q = p.q; T.pstatus = p.status;
if ~isempty(probs), T.pstatus = 'not_validated'; end
T.pred = ['   If stopped now:   ' delivery_text('pred', p, probs, n)];
if S.ref_ssn > 0 && S.ref_ssn ~= ssn && strcmp(S.model, 'M3a') && isempty(probs)
    dref = dose_update('dose', S.eng, S.ref_ssn);
    if isfinite(dref)
        r = predict_delivery_core(S.models, 'M3a', d, dref);
        if ~isempty(r.rel)
            T.rel = sprintf('   vs reference SSN %d (dose %.2f):  odds x%.2f  (90%%: %.2f-%.2f)', S.ref_ssn, dref, ...
                            r.rel.median, r.rel.lo, r.rel.hi);
        end
    end
end
T.table = table_lines_(S, P, ssn);
T.status = status_(S);
[T.ctrl, T.ctrl_warn, T.ctrl_armed] = ctrl_text_(P);
end

function [s, warn, armed] = ctrl_text_(P)
% which decider the controller is calling, and whether the opt-in dose stop (ScopeTool_Decider_Dose) is armed. A limit that is set
% while another decider is selected does nothing, so that is flagged: the controller sets the plain decider back when it initialises.
name = '?';
if isfield(P, 'CONTROLLERNAME') && ischar(P.CONTROLLERNAME), name = P.CONTROLLERNAME; end
lim = Inf;
if isfield(P, 'NMmaxDose') && isnumeric(P.NMmaxDose) && isscalar(P.NMmaxDose) && isreal(P.NMmaxDose) && isfinite(P.NMmaxDose) && P.NMmaxDose > 0
    lim = double(P.NMmaxDose);
end
warn = false; armed = false;
if strcmp(name, 'ScopeTool_Decider_Dose')
    if isfinite(lim)
        s = sprintf('Controller: %s   |   dose stop ARMED at %.2f', name, lim);
        armed = true;
    else
        s = sprintf('Controller: %s   |   dose stop off', name);
    end
elseif isfinite(lim)
    s = sprintf('Controller: %s   |   dose limit %.2f is set but NOT ACTIVE: select ScopeTool_Decider_Dose', name, lim);
    warn = true;
else
    s = sprintf('Controller: %s', name);
end
end

function s = status_(S)
s = sprintf('%d bursts processed   |   dose-only, tested on 2 mice (AAV9, 837 kHz)   |   models file %s', sum(S.eng.ssn_n), S.sha256(1:min(12, end)));
if ~isempty(S.export_note)
    [~, f, e] = fileparts(S.export_note);
    s = sprintf('%s   |   exported %s%s', s, f, e);
end
end

function probs = problems_(S, P)
probs = delivery_guard(S.models, P, S.eng, S.cur_ssn);   % the zero-volt bursts behind the current target's baseline
end

function L = table_lines_(S, P, cur)
nS = numel(S.eng.ssn_n);
if isstruct(P) && isfield(P, 'NumberOfSubSonications') && isscalar(P.NumberOfSubSonications)
    nS = max(nS, P.NumberOfSubSonications);
end
nS = min(max(nS, 1), 24);
probs = {};
if isstruct(P) && isfield(P, 'f') && ~isnan(S.cur_ssn), probs = problems_(S, P); end
L = cell(nS + 1, 1);
L{1} = sprintf('   %-4s %6s %7s %7s   %s', 'SSN', 'Bursts', 'Dose', 'Events', 'If stopped now (90% band)');
for ssn = 1:nS
    [d, n] = dose_update('dose', S.eng, ssn);
    mark = ' '; if ssn == cur, mark = '>'; end
    ev = '--';
    if n > 0 && isstruct(P) && isfield(P, 'NUMWBevents') && ssn <= numel(P.NUMWBevents), ev = sprintf('%d', P.NUMWBevents(ssn)); end
    ds = '--'; ps = '--';
    if isfinite(d)
        ds = sprintf('%.2f', d);
        if ~isempty(probs)
            ps = 'not validated';
        else
            p = predict_delivery_core(S.models, S.model, d);
            switch p.status
                case 'ok',          ps = delivery_text('band', p);
                case 'below_range', ps = 'out of range';
                case 'above_range', ps = 'out of range';
            end
        end
    end
    if n > 0 && isstruct(P) && isfield(P, 'NMDoseStopBurst') && ssn <= numel(P.NMDoseStopBurst) && P.NMDoseStopBurst(ssn) > 0 && ...
            dose_update('current', P, ssn)               % not a stop burst left from an earlier firing
        ps = sprintf('%s   [dose stop at burst %d]', ps, P.NMDoseStopBurst(ssn));
    end
    L{ssn + 1} = sprintf(' %s S%-3d %6d %7s %7s   %s', mark, ssn, n, ds, ev, ps);
end
end

function L = info_lines_(S)
m = S.models.models.(S.model);
r = m.test_mice_7_8;
L = {m.title; ''; m.summary; ''; ...
     sprintf('Test record (Mice 7-8, scored once): RMSE %.1f points, median 90%% band %.0f points wide,', r.rmse_points, r.median_width90_points); ...
     sprintf('%d/%d targets inside the 90%% band, %d/%d inside the 50%% band.', r.inside_90, r.n_targets, r.inside_50, r.n_targets); ...
     ''; 'Limits:'};
lim = S.models.limits;
for k = 1:numel(lim), L{end+1, 1} = ['  - ' lim{k}]; end %#ok<AGROW>
L{end+1, 1} = '';
L{end+1, 1} = sprintf('delivery_models.json sha256 %s  (built %s)', S.sha256(1:min(16, end)), S.models.created);
end

% ================================================================================================
% export (no dialog: uiputfile would block the timer thread)
% ================================================================================================
function [S, path] = export_(S, path)
P = read_p_();
if isempty(path)
    folder = pwd;                                        % next to the controller's data files when it has a folder
    if isstruct(P) && isfield(P, 'workingdirectory') && ischar(P.workingdirectory) && exist(P.workingdirectory, 'dir') == 7
        folder = P.workingdirectory;
    end
    path = fullfile(folder, ['delivery_readout_' datestr(now, 'yyyymmdd_HHMMSS') '.csv']); %#ok<TNOW1,DATST>
end
last = min(numel(S.eng.dose_by_col), numel(P.Sub_Sonication_Index));   % every column the engine has processed
cols = find(isfinite(P.Sub_Sonication_Index(1:last)) & P.Sub_Sonication_Index(1:last) >= 1);
ssn = P.Sub_Sonication_Index(cols)';
dose = S.eng.dose_by_col(cols)';
p = predict_delivery_core(S.models, S.model, dose);
probs = problems_(S, P);
st = p.status;
if ~isempty(probs), st = repmat({'not_validated'}, numel(cols), 1); end
if isscalar(cols), st = {st}; end
fid = fopen(path, 'w');
if fid < 0, error('DeliveryPredictorTool:export', 'cannot write %s', path); end
cleaner = onCleanup(@() fclose(fid));
fprintf(fid, 'ssn,burst,t_in_sonication_s,dose,model,q05,q25,q50,q75,q95,status,in_range,models_sha256,export_time\n');
stamp = datestr(now, 'yyyy-mm-dd HH:MM:SS'); %#ok<TNOW1,DATST>
for k = 1:numel(cols)
    q = 100 * p.q(k, :);
    fprintf(fid, '%d,%d,%.6g,%.10g,%s,%.6g,%.6g,%.6g,%.6g,%.6g,%s,%d,%s,%s\n', ssn(k), P.Burst_Number(cols(k)), ...
            P.T_in_Sonication(cols(k)), dose(k), S.model, q, st{k}, strcmp(st{k}, 'ok'), S.sha256, stamp);
end
end

% ================================================================================================
% the window: created once, then only `set` on existing objects
% ================================================================================================
function H = build_window_(S, vis)
fig = figure('Name', 'Delivery readout', 'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'none', ...
             'Tag', 'DeliveryPredictorTool', 'HandleVisibility', 'off', 'IntegerHandle', 'off', ...
             'Units', 'pixels', 'Position', [120 80 620 800], 'Visible', vis, 'Color', [0.97 0.97 0.97], ...
             'CloseRequestFcn', @(~, ~) DeliveryPredictorTool('Close'));
H = struct('fig', fig);
mono = 'FixedWidth';
tx = @(pos, varargin) uicontrol('Parent', fig, 'Style', 'text', 'Units', 'normalized', 'Position', pos, ...
                                 'HorizontalAlignment', 'left', 'BackgroundColor', [0.97 0.97 0.97], varargin{:});
H.title   = tx([0.03 0.955 0.94 0.035], 'FontWeight', 'bold', 'FontSize', 11);
names = fieldnames(S.models.models);
titles = cellfun(@(n) S.models.models.(n).title, names, 'UniformOutput', false);
H.model   = uicontrol('Parent', fig, 'Style', 'popupmenu', 'Units', 'normalized', 'Position', [0.03 0.915 0.62 0.04], ...
                      'String', titles, 'Callback', @(src, ~) DeliveryPredictorTool('SetModelIndex', get(src, 'Value')));
H.badge   = tx([0.67 0.915 0.30 0.035], 'FontWeight', 'bold', 'ForegroundColor', [0.55 0.30 0], 'FontSize', 8);
H.settings = tx([0.03 0.880 0.94 0.03]);
H.events  = tx([0.03 0.850 0.94 0.03]);
H.target  = tx([0.03 0.815 0.94 0.03], 'FontWeight', 'bold');
H.dose    = tx([0.03 0.785 0.94 0.03], 'FontName', mono);
H.pred    = tx([0.03 0.745 0.94 0.04], 'FontName', mono, 'FontSize', 11);
H.rel     = tx([0.03 0.715 0.72 0.03], 'FontName', mono);
H.ref     = uicontrol('Parent', fig, 'Style', 'popupmenu', 'Units', 'normalized', 'Position', [0.76 0.712 0.21 0.035], ...
                      'String', {'Reference: none'}, 'FontSize', 8, 'TooltipString', ...
                      'odds against a finished target (M3a): pick the target that got the reference treatment', ...
                      'Callback', @(src, ~) DeliveryPredictorTool('SetReference', get(src, 'Value') - 1));
H.ctrl    = tx([0.03 0.688 0.94 0.026], 'FontSize', 9, 'ForegroundColor', [0.35 0.35 0.35]);
H.ax1 = axes('Parent', fig, 'Units', 'normalized', 'Position', [0.10 0.535 0.86 0.15], 'Box', 'off', 'XGrid', 'on', 'YGrid', 'on');
H.ax2 = axes('Parent', fig, 'Units', 'normalized', 'Position', [0.10 0.340 0.86 0.16], 'Box', 'off', 'XGrid', 'on', 'YGrid', 'on');
ylabel(H.ax1, 'dose'); ylabel(H.ax2, 'GFP+ (%)'); xlabel(H.ax2, 'burst');
H.range = patch('Parent', H.ax1, 'XData', [0 1 1 0], 'YData', [0 0 1 1], 'FaceColor', [0.90 0.95 0.90], 'EdgeColor', 'none');
H.dline = line('Parent', H.ax1, 'XData', nan, 'YData', nan, 'Color', [0.12 0.23 0.37], 'LineWidth', 1.8);
H.evt   = line('Parent', H.ax1, 'XData', nan, 'YData', nan, 'LineStyle', 'none', 'Marker', '|', 'MarkerSize', 10, 'Color', [0.7 0 0.1]);
H.q90a  = line('Parent', H.ax2, 'XData', nan, 'YData', nan, 'Color', [0.65 0.72 0.85], 'LineWidth', 1);
H.q90b  = line('Parent', H.ax2, 'XData', nan, 'YData', nan, 'Color', [0.65 0.72 0.85], 'LineWidth', 1);
H.q50a  = line('Parent', H.ax2, 'XData', nan, 'YData', nan, 'Color', [0.40 0.52 0.72], 'LineWidth', 1.2);
H.q50b  = line('Parent', H.ax2, 'XData', nan, 'YData', nan, 'Color', [0.40 0.52 0.72], 'LineWidth', 1.2);
H.qmed  = line('Parent', H.ax2, 'XData', nan, 'YData', nan, 'Color', [0.12 0.23 0.37], 'LineWidth', 1.8);
set(H.ax2, 'YLim', [0 100]);
H.table = uicontrol('Parent', fig, 'Style', 'listbox', 'Units', 'normalized', 'Position', [0.03 0.095 0.94 0.215], ...
                    'FontName', mono, 'FontSize', 9, 'Max', 2, 'Min', 0, 'Value', [], 'BackgroundColor', [1 1 1]);   % scrolls
H.reset  = uicontrol('Parent', fig, 'Style', 'pushbutton', 'Units', 'normalized', 'Position', [0.03 0.040 0.14 0.045], ...
                     'String', 'Reset', 'Callback', @(~, ~) DeliveryPredictorTool('Reset'));
H.export = uicontrol('Parent', fig, 'Style', 'pushbutton', 'Units', 'normalized', 'Position', [0.19 0.040 0.18 0.045], ...
                     'String', 'Export CSV', 'Callback', @(~, ~) DeliveryPredictorTool('Export'));
H.infob  = uicontrol('Parent', fig, 'Style', 'pushbutton', 'Units', 'normalized', 'Position', [0.39 0.040 0.28 0.045], ...
                     'String', 'Model info / limits', 'Callback', @(~, ~) DeliveryPredictorTool('ToggleInfo'));
H.status = tx([0.03 0.005 0.94 0.03], 'FontSize', 8, 'ForegroundColor', [0.4 0.4 0.4]);
end

function redraw_(S, P)
H = S.H;
T = compose_(S, P);
set(H.title, 'String', T.title);
set(H.badge, 'String', T.badge);
names = fieldnames(S.models.models);
set(H.model, 'Value', find(strcmp(names, S.model), 1));
set(H.settings, 'String', T.settings, 'ForegroundColor', tern_(isempty(T.guard), [0 0 0], [0.7 0 0.1]));
set(H.events, 'String', T.events);
set(H.target, 'String', T.target);
set(H.dose, 'String', T.dose);
set(H.pred, 'String', T.pred);
set(H.rel, 'String', T.rel);
set(H.ctrl, 'String', T.ctrl, 'ForegroundColor', tern_(T.ctrl_warn, [0.7 0 0.1], tern_(T.ctrl_armed, [0.55 0.30 0], [0.35 0.35 0.35])));
nref = max([numel(T.table) - 1, S.ref_ssn, 1]);
set(H.ref, 'String', [{'Reference: none'}, arrayfun(@(k) sprintf('vs S%d', k), 1:nref, 'UniformOutput', false)], ...
    'Value', min(S.ref_ssn, nref) + 1, 'Enable', tern_(strcmp(S.model, 'M3a'), 'on', 'off'));
if S.show_info
    set(H.table, 'String', T.info, 'Value', []);
else
    set(H.table, 'String', T.table, 'Value', []);
end
set(H.status, 'String', T.status);
% trajectory of the current target
ssn = S.cur_ssn;
if isfinite(ssn) && isstruct(P) && S.eng.last_big > 0
    cols = find(P.Sub_Sonication_Index(1:S.eng.last_big) == ssn);
    x = P.Burst_Number(cols);
    y = S.eng.dose_by_col(cols);
    p = predict_delivery_core(S.models, S.model, y);
    q = 100 * p.q;
    if ~isempty(T.guard), q(:) = NaN; end
    xmax = max([x(:); 10]);
    if isfield(P, 'NBurstsForSonication') && isscalar(P.NBurstsForSonication), xmax = max(xmax, P.NBurstsForSonication); end
    ymax = max([y(isfinite(y)), S.models.dose.range(2) * 1.05]);
    set(H.dline, 'XData', x, 'YData', y);
    set(H.range, 'XData', [0 xmax xmax 0], 'YData', S.models.dose.range([1 1 2 2])');
    set(H.ax1, 'XLim', [0 xmax], 'YLim', [0 ymax]);
    set(H.ax2, 'XLim', [0 xmax]);
    ev = zeros(1, 0);
    if ssn <= numel(S.events_at), ev = S.events_at{ssn}; end
    set(H.evt, 'XData', ev, 'YData', zeros(size(ev)));
    set(H.q90a, 'XData', x, 'YData', q(:, 1));
    set(H.q90b, 'XData', x, 'YData', q(:, 5));
    set(H.q50a, 'XData', x, 'YData', q(:, 2));
    set(H.q50b, 'XData', x, 'YData', q(:, 4));
    set(H.qmed, 'XData', x, 'YData', q(:, 3));
else
    for h = [H.dline H.evt H.q90a H.q90b H.q50a H.q50b H.qmed]
        set(h, 'XData', nan, 'YData', nan);
    end
end
end

function v = tern_(c, a, b)
if c, v = a; else, v = b; end
end
