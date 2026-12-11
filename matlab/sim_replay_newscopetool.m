function out = sim_replay_newscopetool(mouse, varargin)
%SIM_REPLAY_NEWSCOPETOOL  Replay a saved session through DeliveryPredictorTool the way ScopeToolController calls it.
%
%   out = sim_replay_newscopetool(7)
%   out = sim_replay_newscopetool(7, 'OpenWindow', true, 'CloseAt', 300, 'ReopenAt', 500, 'UseTimer', true)
%
%   Declares the controller's globals (parameters, niscope, AWG, graphics), builds `parameters` the way
%   ScopeToolController does (blocks of NBurstsForSonication columns per target, NaN-initialised indices, NMPREs
%   zeroed before every target and filled only for the first), then adds one burst at a time and calls the hook,
%   DeliveryPredictorTool('Update'). Before and after every call it checks that the globals are unchanged (isequaln).
%
%   Options (name, value):
%     OpenWindow  false   open the readout window (Visible 'off' unless 'Visible', 'on')
%     UseTimer    false   drive the bursts from a MATLAB timer with BusyMode 'drop', as the controller's SONICATOR does
%     Period      0.005   timer period in seconds (UseTimer)
%     UpdateEvery 1       call the hook after every n-th burst (>1 tests the engine's catch-up)
%     CloseAt, ReopenAt   burst numbers at which the window is closed and opened again
%     Verify      true    isequaln of the globals before and after every hook call
%     Model       'M3a'   'M2', 'BubbleBeat', or '' for the defaults (the file's first model): the pop-up's model, and the
%                         dose decider's (parameters.NMDoseModel)
%     Reference   0       SSN of the reference target for the relative readout (0: off)
%     File        ''      models file (default: the one next to the tool)
%     Fault       ''      '' | 'nan' (5% of bursts NaN) | 'drop' (2% of bursts never reach the controller) | 'wrongcarrier'
%     MaxBursts   Inf     stop after this many bursts
%     Decider     ''      ''|'stub'|'dose': also run a decider the way the controller does (feval(parameters.CONTROLLERNAME, bigindex,
%                         index) after the burst is stored, then the controller's clamp and status handling). 'stub' is the test
%                         stand-in for the lab's ScopeTool_Decider (harness_only/StubLabDecider.m); 'dose' is ScopeTool_Decider_Dose
%                         wrapped around it.
%     DoseLimit   Inf     parameters.NMmaxDose (the opt-in dose stop; Decider 'dose' only)
%     PrintEvery  0       parameters.NMDosePrintEvery (0: the decider prints nothing)
%     Hook        true    also call the pop-up hook after every burst (false: the decider alone)
%     ReturnParameters false   put the final `parameters` in out.parameters_final
%     ColdStart   false   skip the decider's warm-up call, so burst 1 pays for loading (measures the fallback)
%     LimitRaw    {}      {value}: assigned verbatim to parameters.NMmaxDose (tests what the decider does with a bad value)
%     StageFail   0       burst at which a field the decider's dose stage needs is deleted (tests the switch-off)
%
%   With a decider, a target whose status becomes 4 ends there (the controller stops its timer at the next tick): the replay does
%   not feed that target's remaining bursts. out.stopped_at has the burst, out.decider the stored numbers.
%
%   out: per-target doses, errors against the Python answers stored in the replay file, `globals_ok`, `hook_errors`,
%   hook times (`t_hook`, `t_max_pct_cycle`, `t_p999_pct_cycle`), and the window checks.
%   Replay files come from scripts/export_replay_mat.py. This harness stands in for the real controller; scripts/newscopetool_trial.py runs the lab's own controller with emulated devices.

opt = struct('OpenWindow', false, 'Visible', 'off', 'UseTimer', false, 'Period', 0.005, 'UpdateEvery', 1, ...
             'CloseAt', [], 'ReopenAt', [], 'Verify', true, 'Model', 'M3a', 'Reference', 0, 'File', '', ...
             'Fault', '', 'MaxBursts', Inf, 'Seed', 1, 'Decider', '', 'DoseLimit', Inf, 'PrintEvery', 0, 'Hook', true, ...
             'ReturnParameters', false, 'StageFail', 0, 'ColdStart', false, 'LimitRaw', {{}});
for k = 1:2:numel(varargin), opt.(varargin{k}) = varargin{k+1}; end

global parameters niscope AWG graphics timers
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'harness_only'));                  % StubLabDecider, shims: harness only, never installed
L = load(fullfile(here, 'replay_data', sprintf('replay_mouse%02d.mat', mouse)));
R = L.R;
rng(opt.Seed);

% ---- the replay in firing order, flattened ----------------------------------------------------
ssn_all = R.Sub_Sonication_Index(:)';
nT = numel(R.ssn_position);
counts = arrayfun(@(k) nnz(ssn_all == k), 1:nT);
starts = [0 cumsum(counts(1:end-1))];
NB = max(counts);
nbins = size(R.NMs, 1);
NMs_src = R.NMs;
has_levels = isfield(R, 'NMCavH2');                      % BubbleBeat's inputs (replay files from 2026-12-10 on)
if has_levels, H_src = R.NMCavH2; W_src = R.NMCavWB; end
if strcmp(opt.Fault, 'nan')
    bad = rand(1, size(NMs_src, 2)) < 0.05;
    NMs_src(:, bad) = NaN;
    if has_levels, H_src(bad) = NaN; W_src(bad) = NaN; end   % the lab decider's levels of a NaN spectrum are NaN
end
skip = false(1, size(NMs_src, 2));
if strcmp(opt.Fault, 'drop'), skip = rand(1, numel(skip)) < 0.02; end
f0 = R.f_0;
if strcmp(opt.Fault, 'wrongcarrier'), f0 = f0 * 0.5; end

% ---- the controller's globals -----------------------------------------------------------------
parameters = struct('f', R.f, 'f_0', f0, 'DummyBursts', R.DummyBursts, 'NumberOfSubSonications', nT, ...
    'NBurstsForSonication', NB, 'NMs', zeros(nbins, NB * nT), 'Burst_Number', nan(1, NB * nT), ...
    'Sub_Sonication_Index', nan(1, NB * nT), 'T_in_Sonication', nan(1, NB * nT), 'NMVoltageHistory', nan(1, NB * nT), ...
    'NMPREs', zeros(nbins, R.DummyBursts), 'NMpresonication_N', 0, 'NUMWBevents', zeros(1, nT), 'NUMWB', 0, ...
    'bigindex', 0, 'index', 0, 'current_SSN', 0, 'interleave_low', R.interleave_low, 'status', 0);
% what a decider reads from the controller (the controller's names; values as ControlTool('Default') has them where it has one)
parameters.CONTROLLERNAME = 'ScopeTool_Decider';
parameters.MINVoltageVal = 0.01; parameters.MAXVoltageVal = 0.06;
parameters.MINVoltage = 0.01; parameters.MAXVoltage = 0.06; parameters.curVoltage = 0.01;
parameters.NextSSNVoltage = 0.01 * ones(1, nT); parameters.MaxSSNVoltage = 0.06 * ones(1, nT);
parameters.MinBurstsForControl = 5; parameters.MaxBurstsForControl = NB;
parameters.NMCavH2 = nan(1, NB * nT); parameters.NMCavSUBH = nan(1, NB * nT);
parameters.NMCavUH = nan(1, NB * nT); parameters.NMCavWB = nan(1, NB * nT);
parameters.flagtrack = nan(1, NB * nT); parameters.NMVoltageAverage = [];
if has_levels   % what BubbleBeat reads besides the levels: the goals (x20) and ScriptTemplate_H3.m's settings
    parameters.NMgoalsSSN = R.NMgoalsSSN; parameters.NMHgoal = R.NMgoalsSSN(1, :);
    parameters.FreqRatios = R.FreqRatios; parameters.ReceiverFreq = R.ReceiverFreq; parameters.usebl = R.usebl;
    parameters.ReplayLevels = true;     % harness only: StubLabDecider leaves the recording's own NMCavH2/NMCavWB alone
end
parameters.ControlButtonEnabled = 1; parameters.NMmaxHsum = Inf; parameters.NMmaxNgood = Inf;
switch opt.Decider
    case 'stub'
        parameters.CONTROLLERNAME = 'StubLabDecider';
    case 'dose'
        clear ScopeTool_Decider_Dose                       % a fresh engine and a fresh models load for every replay
        if ~opt.ColdStart, ScopeTool_Decider_Dose; end     % the warm-up call the Controller Script makes before SONICATE
        parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';
        parameters.NMDoseBaseDecider = 'StubLabDecider';
        parameters.NMDosePrintEvery = opt.PrintEvery;
        if ~isempty(opt.Model), parameters.NMDoseModel = opt.Model; end   % '' : the decider's default (BubbleBeat)
        if isfinite(opt.DoseLimit), parameters.NMmaxDose = opt.DoseLimit; end
end
if ~isempty(opt.LimitRaw), parameters.NMmaxDose = opt.LimitRaw{1}; end
niscope = struct('STOP', 0, 'NAcquireBeforeUpdate', 5, 'SampleRate', 5e6, 'curff', zeros(8, 1), 'Scope', 'replay');
AWG = struct('TWOAWG', 0, 'Frequency', f0, 'Voltage', 0.05);
graphics = struct('NOADD', 0, 'handles', 1:5);
timers = struct('SONICATOR', []);

% ---- the tool ---------------------------------------------------------------------------------
init_args = {};
if ~isempty(opt.File), init_args = {'ModelsFile', opt.File}; end
cf0 = get(groot, 'CurrentFigure');
ca0 = [];
if ~isempty(cf0), ca0 = get(cf0, 'CurrentAxes'); end
if opt.Hook
    DeliveryPredictorTool('Close');
    DeliveryPredictorTool('Init', init_args{:});
    DeliveryPredictorTool('Reset');
    if ~isempty(opt.Model), DeliveryPredictorTool('SetModel', opt.Model); end
    DeliveryPredictorTool('Label', 'Replay');
    DeliveryPredictorTool('SetReference', opt.Reference);
    if opt.OpenWindow, DeliveryPredictorTool('Open', 'Visible', opt.Visible); end
end

out = struct('mouse', mouse, 'n_bursts', 0, 'globals_ok', true, 'globals_first_failure', '', 'hook_errors', 0, ...
             'hook_error_msg', '', 'reopen_points', NaN, 'reopen_expected', NaN, 'timer_ticks', 0, 'timer_dropped', 0, ...
             'stopped_at', zeros(1, nT), 'stop_voltage', nan(1, nT), 'ran', zeros(1, nT), 'voltage', nan(1, sum(counts)), ...
             'vmat', nan(nT, NB), 't_decider', nan(1, sum(counts)));
t_hook = nan(1, sum(counts));
n_hook = 0;
total = 0;                 % bursts delivered to the controller so far
cur_t = 1; cur_i = 0;      % next burst: target, index within the target
done = false;
stop_at = min(sum(counts), opt.MaxBursts);

if ~opt.UseTimer
    while ~done
        feed_next_();
    end
else
    tm = timer('ExecutionMode', 'fixedRate', 'Period', opt.Period, 'BusyMode', 'drop', 'TimerFcn', @(~, ~) timer_tick_());
    start(tm);
    while ~done
        pause(0.02);
    end
    stop(tm);
    out.timer_ticks = tm.TasksExecuted;
    delete(tm);
end
% a last call, as the next burst's would be (matters when UpdateEvery > 1)
if opt.Hook, call_hook_(); end

% ---- results ----------------------------------------------------------------------------------
out.n_bursts = total;
out.cycle_s = R.Cycle;
if opt.Hook
    St = DeliveryPredictorTool('State');
    out.state_disabled = St.disabled;
    out.dose_final = nan(1, nT);
    for k = 1:nT, out.dose_final(k) = dose_update('dose', St.eng, k); end
    out.dose_expected = R.py_dose_final;
    if strcmp(opt.Fault, '') && opt.MaxBursts == Inf && ~St.disabled && ~any(out.stopped_at)
        out.dose_rel_err = max(abs(out.dose_final - R.py_dose_final) ./ R.py_dose_final);
        out.dose_by_burst_rel_err = nan;
        if opt.UpdateEvery == 1
            % the engine's per-column dose is laid out in blocks; compare burst by burst against Python's firing-order list
            cols = zeros(1, sum(counts)); c = 0;
            for k = 1:nT, cols(c+1:c+counts(k)) = (k-1)*NB + (1:counts(k)); c = c + counts(k); end
            out.dose_by_burst_rel_err = max(abs(St.eng.dose_by_col(cols) - R.py_dose_by_burst) ./ R.py_dose_by_burst);
        end
        mq = 0;
        for k = 1:nT
            for m = {'M3a', 'M2'}
                if ~isfield(St.models.models, m{1}), continue; end    % a retrained file may hold neither (check_drop_in.m)
                p = predict_delivery_core(St.models, m{1}, R.py_dose_final(k));
                ref = R.(['py_q_' m{1}])(k, :);
                if strcmp(p.status, 'ok'), mq = max(mq, max(abs(p.q - ref))); end
            end
        end
        out.quantile_abs_err = mq;
        out.B_rel_err = abs(St.eng.B - R.py_B) / R.py_B;
    end
    out.text_final = DeliveryPredictorTool('Text');
    t = DeliveryPredictorTool('Timing');
    out.t_hook = t(isfinite(t));
    if ~isempty(out.t_hook)
        out.t_max_pct_cycle = 100 * max(out.t_hook) / R.Cycle;
        out.t_p999_pct_cycle = 100 * prctile_(out.t_hook, 99.9) / R.Cycle;
        out.t_median_us = 1e6 * median(out.t_hook);
    end
end
if strcmp(opt.Decider, 'dose') && isfield(parameters, 'NMDose')
    D = struct('dose_final', nan(1, nT), 'state_final', nan(1, nT), 'q_final', nan(nT, 5), 'dose_rel_err', NaN, ...
               'stop_burst', parameters.NMDoseStopBurst, 'n_series', numel(parameters.NMDose));
    err = 0;
    for k = 1:nT
        if out.ran(k) == 0, continue; end
        blk = (k - 1) * NB + (1:out.ran(k));
        D.dose_final(k) = parameters.NMDose(blk(end));
        D.state_final(k) = parameters.NMDoseState(blk(end));
        D.q_final(k, :) = parameters.NMDeliveryQ(:, blk(end))';
        if strcmp(opt.Fault, '')
            ref = R.py_dose_by_burst(starts(k) + (1:out.ran(k)));
            err = max(err, max(abs(parameters.NMDose(blk) - ref) ./ ref));
        end
    end
    D.dose_rel_err = err;
    D.bb = [];
    bb_model = '';
    if isfield(parameters, 'NMDoseModel'), bb_model = parameters.NMDoseModel; end
    if isfield(parameters, 'NMDoseLevel') && isfield(R, 'py_bb_level') && strcmp(opt.Fault, '') && ...
            (isempty(bb_model) || strcmp(bb_model, 'BubbleBeat'))
        % BubbleBeat: the stored terms, states and quantiles against Python's, burst by burst (names kept apart from
        % the nested functions' variables, which share this workspace)
        bb_code = [1 2 3 0 5];         % Python's status 0..4 (ok, below, above, no_dose, out_of_range) as NMDoseState
        bb_el = 0; bb_es = 0; bb_eq = 0; bb_bad = 0;
        for k = 1:nT
            if out.ran(k) == 0, continue; end
            bb_blk = (k - 1) * NB + (1:out.ran(k));
            bb_src = starts(k) + (1:out.ran(k));
            bb_pl = R.py_bb_level(bb_src); bb_pl(~R.py_bb_level_on(bb_src)) = NaN;
            bb_ps = R.py_bb_sync(bb_src); bb_ps(~R.py_bb_sync_on(bb_src)) = NaN;
            bb_ml = parameters.NMDoseLevel(bb_blk); bb_ms = parameters.NMDoseSync(bb_blk);
            bb_bad = bb_bad + nnz(isfinite(bb_pl) ~= isfinite(bb_ml)) + nnz(isfinite(bb_ps) ~= isfinite(bb_ms));
            bb_f = isfinite(bb_pl) & isfinite(bb_ml); if any(bb_f), bb_el = max(bb_el, max(abs(bb_pl(bb_f) - bb_ml(bb_f)))); end
            bb_f = isfinite(bb_ps) & isfinite(bb_ms); if any(bb_f), bb_es = max(bb_es, max(abs(bb_ps(bb_f) - bb_ms(bb_f)))); end
            bb_bad = bb_bad + nnz(parameters.NMDoseState(bb_blk) ~= bb_code(R.py_status_bb_by_burst(bb_src) + 1));
            bb_q = parameters.NMDeliveryQ(:, bb_blk)'; bb_pq = R.py_q_bb_by_burst(bb_src, :);
            bb_bad = bb_bad + nnz(isfinite(bb_q) ~= isfinite(bb_pq));
            bb_f = isfinite(bb_q) & isfinite(bb_pq); if any(bb_f(:)), bb_eq = max(bb_eq, max(abs(bb_q(bb_f) - bb_pq(bb_f)))); end
        end
        D.bb = struct('level_err', bb_el, 'sync_err', bb_es, 'q_err', bb_eq, 'mismatches', bb_bad);
    end
    out.decider = D;
end
if opt.ReturnParameters, out.parameters_final = parameters; end
cf1 = get(groot, 'CurrentFigure');
out.currentfigure_unchanged = isequal(cf0, cf1);
if ~isempty(cf0) && ishghandle(cf0), out.currentaxes_unchanged = isequal(ca0, get(cf0, 'CurrentAxes')); else, out.currentaxes_unchanged = true; end
if opt.Hook && opt.OpenWindow && ~isempty(opt.Visible)
    DeliveryPredictorTool('Close');
end

% ============================================ nested ===========================================
    function feed_next_()
        if total >= stop_at
            done = true;
            return
        end
        tk = cur_t; ti = cur_i + 1;
        if ti > counts(tk)
            cur_t = cur_t + 1; cur_i = 0;
            if cur_t > nT, done = true; return; end
            tk = cur_t; ti = 1;
        end
        if ti == 1, init_target_(tk); end
        cur_i = ti;
        c = starts(tk) + ti;                             % column in the flattened replay
        total = total + 1;
        if skip(c), return; end                          % a burst the controller never received (BusyMode 'drop')
        out.ran(tk) = ti;
        big = (tk - 1) * NB + ti;
        parameters.bigindex = big;
        parameters.index = ti;
        parameters.NMs(:, big) = NMs_src(:, c);
        parameters.T_in_Sonication(big) = R.T_in_Sonication(c);
        parameters.Burst_Number(big) = ti;
        parameters.Sub_Sonication_Index(big) = tk;
        parameters.NMVoltageHistory(big) = R.NMVoltageHistory(c);
        if has_levels                                    % as the lab decider stores them for this burst
            parameters.NMCavH2(big) = H_src(c); parameters.NMCavWB(big) = W_src(c);
        end
        if R.wb_event(c) > 0, parameters.NUMWBevents(tk) = parameters.NUMWBevents(tk) + 1; end
        if opt.StageFail > 0 && total == opt.StageFail
            parameters = rmfield(parameters, 'NBurstsForSonication');   % a field the decider's dose stage needs
        end
        if ~isempty(opt.Decider)
            call_decider_(tk, ti);
            if parameters.status == 4 && ti < counts(tk)
                out.stopped_at(tk) = ti;
                out.stop_voltage(tk) = parameters.NextSSNVoltage(tk);
                cur_i = counts(tk);                      % the controller stops this target's timer at the next tick
            end
        end
        if opt.Hook && (opt.UpdateEvery <= 1 || mod(total, opt.UpdateEvery) == 0), call_hook_(); end
        if opt.Hook && ~isempty(opt.CloseAt) && total == opt.CloseAt, DeliveryPredictorTool('Close'); end
        if opt.Hook && ~isempty(opt.ReopenAt) && total == opt.ReopenAt
            DeliveryPredictorTool('Open', 'Visible', opt.Visible);
            Sx = DeliveryPredictorTool('State');
            out.reopen_points = numel(get(Sx.H.dline, 'XData'));
            out.reopen_expected = ti;
        end
    end

    function init_target_(tk)
        % what init_current_sonication_data does to the arrays this tool reads
        blk = (tk - 1) * NB + (1:NB);
        parameters.Burst_Number(blk) = nan;
        parameters.Sub_Sonication_Index(blk) = nan;
        parameters.NMs(:, blk) = 0;
        parameters.NMPREs = zeros(nbins, R.DummyBursts);
        parameters.NUMWBevents(tk) = 0;
        parameters.NUMWB = 0;
        parameters.status = 0;
        parameters.curVoltage = parameters.MINVoltageVal;
        parameters.NextSSNVoltage(tk) = parameters.MINVoltageVal;
        parameters.MaxSSNVoltage(tk) = parameters.MAXVoltageVal;
        parameters.NMCavH2(blk) = nan; parameters.NMCavSUBH(blk) = nan;
        parameters.NMCavUH(blk) = nan; parameters.NMCavWB(blk) = nan;
        parameters.flagtrack(blk) = nan;
        parameters.current_SSN = tk;
        parameters.bigindex = (tk - 1) * NB;
        parameters.index = 0;
        if tk == 1                                         % getDummys runs for the first target only
            parameters.NMPREs = R.NMPREs;
            parameters.NMpresonication_N = R.DummyBursts;
        end
    end

    function call_decider_(tk, ti)
        % what ScopeToolController('sonication_data') does around the decider call (lines 445-446, 543-552, 577-587, 621)
        parameters.curVoltage = round(10000 * parameters.NextSSNVoltage(tk)) / 10000;
        parameters.MAXVoltage = parameters.MaxSSNVoltage(tk);
        if ti < parameters.MinBurstsForControl, st = 0;
        elseif ti < parameters.MaxBurstsForControl, st = 1;
        elseif ti < NB, st = 3;
        else, st = 4;
        end
        parameters.status = st;
        t0 = tic;
        v = feval(parameters.CONTROLLERNAME, parameters.bigindex, parameters.index);
        out.t_decider(total) = toc(t0);
        if v < 0, v = 0; end
        if v > parameters.MAXVoltage, v = parameters.MAXVoltage; end
        parameters.NextSSNVoltage(tk) = v;
        out.voltage(total) = v;
        out.vmat(tk, ti) = v;
    end

    function call_hook_()
        if opt.Verify, snap = {parameters, niscope, AWG, graphics}; end
        t0 = tic;
        try
            DeliveryPredictorTool('Update');
        catch ME
            out.hook_errors = out.hook_errors + 1;
            out.hook_error_msg = ME.message;
        end
        n_hook = n_hook + 1;
        t_hook(n_hook) = toc(t0);
        if opt.Verify && out.globals_ok
            now_ = {parameters, niscope, AWG, graphics};
            nm = {'parameters', 'niscope', 'AWG', 'graphics'};
            for q = 1:4
                if ~isequaln(snap{q}, now_{q})
                    out.globals_ok = false;
                    out.globals_first_failure = sprintf('%s changed at burst %d', nm{q}, total);
                end
            end
        end
    end

    function timer_tick_()
        out.timer_ticks = out.timer_ticks + 1;
        feed_next_();
    end
end

function v = prctile_(x, p)
% no Statistics Toolbox: linear-interpolated percentile of a vector
x = sort(x(:));
n = numel(x);
r = 1 + (n - 1) * p / 100;
lo = floor(r); hi = ceil(r);
v = x(lo) + (r - lo) * (x(hi) - x(lo));
end
