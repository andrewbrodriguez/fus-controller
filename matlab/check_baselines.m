function r = check_baselines()
%CHECK_BASELINES  Per-target baselines in the dose decider and the readout window, on a made-up session in the controller's layout.
%
%   r = check_baselines()
%
%   The controller records zero-volt bursts (getDummys) only for the first target of each SONICATE press, and zeroes NMPREs
%   before every target (init_current_sonication_data). This builds a session of 5 targets fired in two presses (targets
%   1-3, then 4-5, each press with its own zero-volt bursts) and then fires target 2 again in a third press, with the dose
%   decider (ScopeTool_Decider_Dose around the harness's stand-in decider) and the window's hook called every burst. It checks:
%     a. at every burst, each target's stored dose (NMDose) and the window's dose equal the formula with the baseline of
%        the press the target was fired in
%     b. the second press leaves targets 1-3 alone; firing target 2 again changes target 2 only, and the window still
%        lists every target
%     c. NMDoseBaseline / NMDoseBaselineN hold each target's baseline
%     d. the window's Reset in the middle of target 5 (NMPREs zeroed by then): its next Update gives back every dose, from
%        the decider's records
%     e. `clear ScopeTool_Decider_Dose` in the middle of target 5: the decider's later doses are unchanged
%     f. without the dose decider (no records), a Reset in target 5 leaves the window with no dose for targets fired in an
%        earlier press, rather than a wrong one, and with the right one for the targets of the next press
%     g. the controller's Initialize sets the plain decider back and leaves the NMDose* fields alone: the new session's targets
%        run with no decider writing records, the old session's records still in `parameters`. The window takes the new press's
%        baseline (not the old records), and shows no dose-stop tag left from the old session
%     h. the dose decider selected in the middle of a firing: it clears what an earlier firing left for the target (stop burst,
%        baseline) and starts from the zero-volt bursts the controller has then
%     i. the rule that tells a record's firing: NMDoseStart against StartTime
%   The made-up controller stamps StartTime(k) as each target's timer starts, as ScopeToolController.m line 387 does.
%   Synthetic spectra; no hardware and no replay files. Used by run_checks.m.

global parameters niscope AWG graphics timers %#ok<GVMIS>
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'harness_only'));
rng(7);
tick = 0;                                                 % the made-up controller's clock: StartTime values, all different
nbins = 301; NB = 30; nT = 5; nPre = 5;
f0 = 837e3;
f = 2 * f0 + 19.0735 * ((0:nbins-1)' - 150);
[~, i0] = min(abs(f - 2 * f0));
W = (i0 - 20):(i0 + 20);
area = @(x) sum(x(W, :), 1);
pre = {rand(nbins, nPre) + 0.5, 1.8 * (rand(nbins, nPre) + 0.5), 0.7 * (rand(nbins, nPre) + 0.5)};
Bp = cellfun(@(x) mean(area(x)), pre);
counts = [20 25 18 22 15];
data = cell(1, nT);
for t0 = 1:nT, data{t0} = (rand(nbins, counts(t0)) + 0.5) .* (1 + 0.04 * (1:counts(t0))); end

r = struct('dose_err', 0, 'window_err', 0, 'press2_untouched', false, 'rerun_only_target2', false, 'window_lists_all', false, ...
           'records_ok', false, 'reset_recovered', false, 'clear_recovered', false, 'nodecider_reset_nan', false, ...
           'nodecider_next_press_ok', false, 'records', [], 'expected_B', [], ...
           'stop_tag_shown_when_current', false, 'reinit_old_records_left', false, 'reinit_doses_ok', false, ...
           'reinit_stop_tag_hidden', false, 'switch_cleared', false, 'switch_doses_ok', false, 'switch_stamp_ok', false, ...
           'switch_stop_tag_hidden', false, 'current_rule', false);

% ================================ with the dose decider =======================================================
new_session_('ScopeTool_Decider_Dose');
ref = nan(1, nT);                                         % the baseline each target's current firing should use
fire_(1, data{1}, pre{1}, 1, true, []);
fire_(2, data{2}, [], 1, true, []);
fire_(3, data{3}, [], 1, true, []);
d13 = final_doses_();
fire_(4, data{4}, pre{2}, 2, true, []);
fire_(5, data{5}, [], 2, true, struct('reset', 8, 'clear', 10));
d5 = final_doses_();
r.press2_untouched = max(abs(d5(1:3) - d13(1:3)) ./ d13(1:3)) <= 1e-14;
r.records = [parameters.NMDoseBaseline; parameters.NMDoseBaselineN];
r.expected_B = Bp([1 1 1 2 2]);
r.records_ok = max(abs(parameters.NMDoseBaseline(1:nT) - r.expected_B) ./ r.expected_B) <= 1e-12 && ...
               all(parameters.NMDoseBaselineN(1:nT) == nPre);
new2 = (rand(nbins, 12) + 0.5) * 1.3;
fire_(2, new2, pre{3}, 3, true, []);                     % target 2 again, in a third press
d2 = final_doses_();
St = DeliveryPredictorTool('State');
r.rerun_only_target2 = max(abs(d2([1 3 4 5]) - d5([1 3 4 5])) ./ d5([1 3 4 5])) <= 1e-14 && ...
                       abs(d2(2) - (5 + sum(area(new2)) / Bp(3)) / 1e4) <= 1e-12 * d2(2) && ...
                       abs(parameters.NMDoseBaseline(2) - Bp(3)) <= 1e-12 * Bp(3);
T = DeliveryPredictorTool('Text');
dw = arrayfun(@(k) dose_update('dose', St.eng, k), 1:nT);
r.window_lists_all = numel(T.table) == nT + 1 && all(isfinite(dw)) && max(abs(dw - d2) ./ d2) <= 1e-12;

% ================================ without it: the window alone ===============================================
new_session_('StubLabDecider');
ref = nan(1, nT);
fire_(1, data{1}, pre{1}, 1, false, []);
fire_(2, data{2}, [], 1, false, []);
fire_(3, data{3}, [], 1, false, []);
fire_(4, data{4}, pre{2}, 2, false, []);
fire_(5, data{5}, [], 2, false, struct('reset', 8, 'clear', 0));
St = DeliveryPredictorTool('State');
dn = arrayfun(@(k) dose_update('dose', St.eng, k), 1:nT);
r.nodecider_reset_nan = all(isnan(dn));                  % NMPREs is zeroed in target 5 and there are no records: no dose
fire_(1, data{1} * 1.1, pre{3}, 3, false, []);           % a third press: target 1 again, new zero-volt bursts
St = DeliveryPredictorTool('State');
dn = arrayfun(@(k) dose_update('dose', St.eng, k), 1:nT);
r.nodecider_next_press_ok = abs(dn(1) - (5 + sum(area(data{1} * 1.1)) / Bp(3)) / 1e4) <= 1e-12 * dn(1) && all(isnan(dn(2:nT)));
% ================================ g. the controller initialises again: the plain decider is back ==============================
new_session_('ScopeTool_Decider_Dose');
fire_(1, data{1}, pre{1}, 1, false, []);                 % press 1, the dose decider selected: it records Bp(1) and stamps it
fire_(2, data{2}, [], 1, false, []);
parameters.NMDoseStopBurst(2) = 9;                       % as if the dose stop had ended target 2 (it is not armed in this check)
Tg1 = DeliveryPredictorTool('Text');
r.stop_tag_shown_when_current = any(contains(Tg1.table, 'dose stop at burst 9'));
rec_old = parameters.NMDoseBaseline(1:2);
initialise_('StubLabDecider');                           % Initialize + init_sonication_data: the lab's decider again, NMDose* untouched
fire_(1, data{1}, pre{2}, 2, false, []);                 % the new session's one press, at another zero-volt level; no records written
fire_(2, data{2}, [], 2, false, []);
Sg = DeliveryPredictorTool('State');
dg = arrayfun(@(k) dose_update('dose', Sg.eng, k), 1:2);
wantg = arrayfun(@(k) (5 + sum(area(data{k})) / Bp(2)) / 1e4, 1:2);
Tg2 = DeliveryPredictorTool('Text');
r.reinit_old_records_left = all(abs(rec_old - Bp(1)) <= 1e-12 * Bp(1)) && all(abs(parameters.NMDoseBaseline(1:2) - Bp(1)) <= 1e-12 * Bp(1)) && ...
                            parameters.NMDoseStopBurst(2) == 9;
r.reinit_doses_ok = max(abs(dg - wantg) ./ wantg) <= 1e-12;
r.reinit_stop_tag_hidden = ~any(contains(Tg2.table, 'dose stop at burst'));

% ================================ h. the dose decider selected in the middle of a firing =====================================
new_session_('ScopeTool_Decider_Dose');
fire_(1, data{1}, pre{1}, 1, false, []);                 % press 1 under the dose decider ...
parameters.NMDoseStopBurst(1) = 7;                       % ... which stopped target 1 at burst 7 (by hand: the stop is not armed here)
parameters.CONTROLLERNAME = 'StubLabDecider';
fire_(1, data{1}, pre{2}, 2, false, struct('reset', 0, 'clear', 0, 'switch', 10));   % target 1 again, press 2; dose decider from burst 10
nbh = size(data{1}, 2);
wantd = arrayfun(@(i) (5 + sum(area(data{1}(:, 1:i))) / Bp(2)) / 1e4, 10:nbh);
Sh = DeliveryPredictorTool('State');
Th = DeliveryPredictorTool('Text');
r.switch_cleared = parameters.NMDoseStopBurst(1) == 0 && abs(parameters.NMDoseBaseline(1) - Bp(2)) <= 1e-12 * Bp(2) && ...
                   all(isnan(parameters.NMDose(1:9)));
r.switch_doses_ok = max(abs(parameters.NMDose(10:nbh) - wantd) ./ wantd) <= 1e-12 && ...
                    abs(dose_update('dose', Sh.eng, 1) - wantd(end)) <= 1e-12 * wantd(end);
r.switch_stamp_ok = parameters.NMDoseStart(1) == parameters.StartTime(1);
r.switch_stop_tag_hidden = ~any(contains(Th.table, 'dose stop at burst'));

% ================================ i. the rule itself ============================================================================
Pt = struct('StartTime', [5 6], 'NMDoseStart', [5 7]);
r.current_rule = isequal(arrayfun(@(k) dose_update('current', Pt, k), 1:2), [true false]) && ...
                 dose_update('current', struct('StartTime', [5 6]), 2) && ...                              % no stamp field: cannot tell, trusted
                 dose_update('current', struct('StartTime', [0 0], 'NMDoseStart', [1 2]), 1) && ...        % StartTime unknown: trusted
                 ~dose_update('current', struct('StartTime', [5 6], 'NMDoseStart', [5 NaN]), 2) && ...      % a stamp field with no stamp
                 ~dose_update('current', struct('StartTime', [5 6], 'NMDoseStart', 5), 2) && ...            % a stamp array too short
                 isnan(dose_update('start', struct('StartTime', [5 0]), 2)) && dose_update('start', Pt, 1) == 5;
DeliveryPredictorTool('Close');
clear ScopeTool_Decider_Dose

% ================================ nested ======================================================================
    function initialise_(decider)
        % what ScopeToolController('Initialize') and init_sonication_data do to the fields this check uses: the controller's own
        % arrays are emptied, StartTime is zeroed and the decider is set to the lab's; the decider's NMDose* fields are not touched
        n = NB * nT;
        parameters.Burst_Number = nan(1, n);
        parameters.Sub_Sonication_Index = nan(1, n);
        parameters.T_in_Sonication = nan(1, n);
        parameters.NMs = zeros(nbins, n);
        parameters.NMVoltageHistory = nan(1, n);
        parameters.StartTime = zeros(1, nT);
        parameters.index = 0;
        parameters.status = 0;
        parameters.CONTROLLERNAME = decider;
    end

    function new_session_(decider)
        parameters = struct('f', f, 'f_0', f0, 'DummyBursts', nPre, 'NumberOfSubSonications', nT, 'NBurstsForSonication', NB, ...
            'NMs', zeros(nbins, NB * nT), 'Burst_Number', nan(1, NB * nT), 'Sub_Sonication_Index', nan(1, NB * nT), ...
            'T_in_Sonication', nan(1, NB * nT), 'NMVoltageHistory', nan(1, NB * nT), 'NMPREs', zeros(nbins, nPre), ...
            'NMpresonication_N', 0, 'NUMWBevents', zeros(1, nT), 'NUMWB', 0, 'bigindex', 0, 'index', 0, 'current_SSN', 0, ...
            'interleave_low', 0, 'status', 0, 'CONTROLLERNAME', decider, 'MINVoltageVal', 0.01, 'MAXVoltageVal', 0.06, ...
            'MINVoltage', 0.01, 'MAXVoltage', 0.06, 'curVoltage', 0.01, 'NextSSNVoltage', 0.01 * ones(1, nT), ...
            'MaxSSNVoltage', 0.06 * ones(1, nT), 'MinBurstsForControl', 5, 'MaxBurstsForControl', NB, ...
            'NMCavH2', nan(1, NB * nT), 'NMCavSUBH', nan(1, NB * nT), 'NMCavUH', nan(1, NB * nT), 'NMCavWB', nan(1, NB * nT), ...
            'flagtrack', nan(1, NB * nT), 'NMVoltageAverage', [], 'ControlButtonEnabled', 1, 'NMmaxHsum', Inf, 'NMmaxNgood', Inf, ...
            'NMDoseBaseDecider', 'StubLabDecider', 'NMDosePrintEvery', 0, 'StartTime', zeros(1, nT));
        niscope = struct('STOP', 0, 'NAcquireBeforeUpdate', 5, 'SampleRate', 5e6, 'curff', zeros(8, 1), 'Scope', 'check');
        AWG = struct('TWOAWG', 0, 'Frequency', f0, 'Voltage', 0.05);
        graphics = struct('NOADD', 0, 'handles', 1:5);
        timers = struct('SONICATOR', []);
        clear ScopeTool_Decider_Dose
        if strcmp(decider, 'ScopeTool_Decider_Dose'), evalc('ScopeTool_Decider_Dose'); end
        DeliveryPredictorTool('Close');
        DeliveryPredictorTool('Init');
        DeliveryPredictorTool('Reset');
    end

    function fire_(k, X, zv, press, with_decider, events)
        % what SONICATE does for one target: init_current_sonication_data, getDummys for the first target of a press, the bursts
        blk = (k - 1) * NB + (1:NB);
        parameters.Burst_Number(blk) = nan;
        parameters.Sub_Sonication_Index(blk) = nan;
        parameters.NMs(:, blk) = 0;
        parameters.NMPREs = zeros(nbins, nPre);
        parameters.NUMWBevents(k) = 0;
        parameters.status = 0;
        parameters.current_SSN = k;
        parameters.NextSSNVoltage(k) = parameters.MINVoltageVal;
        if ~isempty(zv)
            parameters.NMPREs = zv;
            parameters.NMpresonication_N = nPre;
        end
        ref(k) = Bp(press);
        tick = tick + 1;
        parameters.StartTime(k) = 739000 + 1e-3 * tick;   % ScopeToolController.m line 387: as the target's timer starts
        for i = 1:size(X, 2)
            c = (k - 1) * NB + i;
            parameters.NMs(:, c) = X(:, i);
            parameters.Burst_Number(c) = i;
            parameters.Sub_Sonication_Index(c) = k;
            parameters.T_in_Sonication(c) = i;
            parameters.NMVoltageHistory(c) = parameters.curVoltage;
            parameters.bigindex = c;
            parameters.index = i;
            if ~isempty(events) && i == events.reset, DeliveryPredictorTool('Reset'); end
            if ~isempty(events) && i == events.clear, clear ScopeTool_Decider_Dose; end
            if ~isempty(events) && isfield(events, 'switch') && i == events.switch, parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose'; end
            parameters.curVoltage = parameters.NextSSNVoltage(k);
            v = quiet_feval_(parameters.CONTROLLERNAME, c, i);
            parameters.NextSSNVoltage(k) = min(max(v, 0), parameters.MAXVoltage);
            DeliveryPredictorTool('Update');
            want = (5 + sum(area(X(:, 1:i))) / ref(k)) / 1e4;
            Sx = DeliveryPredictorTool('State');
            dw = dose_update('dose', Sx.eng, k);
            if with_decider
                r.dose_err = max(r.dose_err, abs(parameters.NMDose(c) - want) / want);
                r.window_err = max(r.window_err, abs(dw - want) / want);
                if ~isempty(events) && i == events.reset, r.reset_recovered = abs(dw - want) <= 1e-12 * want; end
                if ~isempty(events) && i == events.clear   % the first call after the clear starts a fresh engine
                    r.clear_recovered = abs(parameters.NMDose(c) - want) <= 1e-12 * want;
                end
            end
        end
    end

    function d = final_doses_()
        d = nan(1, nT);
        for kk = 1:nT
            cols = find(parameters.Sub_Sonication_Index == kk);
            if ~isempty(cols), d(kk) = parameters.NMDose(cols(end)); end
        end
    end
end

function v = quiet_feval_(name, a, b) %#ok<INUSD>
% the decider's call, without what it prints (the line a fresh start prints)
v = [];
evalc('v = feval(name, a, b);');
end
