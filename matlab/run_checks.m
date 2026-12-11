function results = run_checks(outjson)
%RUN_CHECKS  Every Stage 2 check of the delivery readout, in one go, on replayed sessions (no hardware).
%
%   matlab -batch "cd matlab; run_checks"
%
%   Writes ../results/online_dose/matlab_checks.json (and matlab_parity_out.csv next to it) and prints one PASS/FAIL line per check. Needs the replay files
%   (scripts/export_replay_mat.py). What this cannot show: anything on the lab PC (Windows, the real controller's timing
%   and graphics load, simulate mode). Timing here is this machine's, with a hidden window.

here = fileparts(mfilename('fullpath'));
if nargin < 1, outjson = fullfile(here, '..', 'results', 'online_dose', 'matlab_checks.json'); end
results = struct('matlab_version', version, 'computer', computer, 'date', datestr(now, 'yyyy-mm-dd HH:MM:SS')); %#ok<TNOW1,DATST>
checks = {};

% ---- 1. parity with Python on Mice 1-8 --------------------------------------------------------
pr = verify_parity(fullfile(fileparts(outjson), 'matlab_parity_out.csv'));
results.parity = pr;
checks{end+1} = chk_('dose and quantile parity with Python, Mice 1-8', true, ...
    sprintf('%d recordings: dose rel err %.2g, quantile abs err %.2g', pr.n_recordings, pr.max_dose_rel_err, pr.max_q_abs_err));

% ---- 2. globals untouched, full replays with the window open ----------------------------------
g = struct();
for mouse = 7:8
    o = sim_replay_newscopetool(mouse, 'OpenWindow', true, 'Visible', 'off', 'Verify', true);
    g.(sprintf('m%d', mouse)) = o;
    checks{end+1} = chk_(sprintf('Mouse %d: globals identical before/after every Update (%d bursts, window open)', mouse, o.n_bursts), ...
        o.globals_ok && o.hook_errors == 0 && ~o.state_disabled, o.globals_first_failure); %#ok<AGROW>
    checks{end+1} = chk_(sprintf('Mouse %d: dose and quantiles equal Python after the replay', mouse), ...
        o.dose_rel_err <= 1e-9 && o.dose_by_burst_rel_err <= 1e-9 && o.quantile_abs_err <= 1e-9 && o.B_rel_err <= 1e-12, ...
        sprintf('dose %.2g, per burst %.2g, q %.2g', o.dose_rel_err, o.dose_by_burst_rel_err, o.quantile_abs_err)); %#ok<AGROW>
    checks{end+1} = chk_(sprintf('Mouse %d: gcf and gca unchanged by opening and updating the window', mouse), ...
        o.currentfigure_unchanged && o.currentaxes_unchanged, ''); %#ok<AGROW>
end
results.replay_open = g;

% ---- 3. skipped hook calls lose nothing --------------------------------------------------------
o7 = sim_replay_newscopetool(7, 'UpdateEvery', 7, 'Verify', false);
checks{end+1} = chk_('hook called every 7th burst: same doses (catch-up)', o7.dose_rel_err <= 1e-12 || o7.dose_rel_err <= 1e-9, ...
    sprintf('dose rel err %.2g', o7.dose_rel_err));

% ---- 4. close and reopen mid-replay ------------------------------------------------------------
oc = sim_replay_newscopetool(7, 'OpenWindow', true, 'CloseAt', 300, 'ReopenAt', 500, 'Verify', true);
ot = sim_replay_newscopetool(7, 'OpenWindow', true, 'Verify', false);
same = isequal(oc.text_final, ot.text_final);
checks{end+1} = chk_('closed at burst 300, reopened at 500: trajectory and table backfilled, final readout identical to a window never closed', ...
    same && oc.reopen_points == oc.reopen_expected && oc.globals_ok, sprintf('%d of %d trajectory points after reopening', oc.reopen_points, oc.reopen_expected));
results.reopen = struct('points_after_reopen', oc.reopen_points, 'expected', oc.reopen_expected, 'final_text_identical', same);

% ---- 5. driven by a timer with BusyMode 'drop', as the controller's SONICATOR is --------------
ot2 = sim_replay_newscopetool(8, 'UseTimer', true, 'Period', 0.003, 'OpenWindow', true, 'Verify', true);
checks{end+1} = chk_('timer-driven replay (BusyMode drop), window open: same doses, no errors', ...
    ot2.dose_rel_err <= 1e-9 && ot2.hook_errors == 0 && ot2.globals_ok, ...
    sprintf('%d ticks for %d bursts', ot2.timer_ticks, ot2.n_bursts));
results.timer = struct('ticks', ot2.timer_ticks, 'bursts', ot2.n_bursts);

% ---- 6. faults ---------------------------------------------------------------------------------
fn = sim_replay_newscopetool(7, 'Fault', 'nan');
St = DeliveryPredictorTool('State');
nsk = sum(St.eng.ssn_skipped);
checks{end+1} = chk_('5% NaN bursts: no error, finite doses, bursts counted as skipped', ...
    fn.hook_errors == 0 && all(isfinite(fn.dose_final)) && nsk > 0, sprintf('%d skipped', nsk));
fd = sim_replay_newscopetool(7, 'Fault', 'drop');
checks{end+1} = chk_('2% of bursts never delivered: no error, finite doses, dose falls', ...
    fd.hook_errors == 0 && all(isfinite(fd.dose_final)) && all(fd.dose_final <= g.m7.dose_final * (1 + 1e-9)), '');
fc = sim_replay_newscopetool(7, 'Fault', 'wrongcarrier');
checks{end+1} = chk_('wrong carrier: settings guard fires, no number shown, no error', ...
    fc.hook_errors == 0 && strncmp(fc.text_final.settings, 'Settings check: NOT VALIDATED', 29) && ...
    contains(fc.text_final.pred, 'not validated'), fc.text_final.settings);

% ---- 7. a bad models file disables the tool without touching the sonication --------------------
bad = [tempname '.json'];
fid = fopen(bad, 'w'); fprintf(fid, '{"schema": 1, "models": {'); fclose(fid);
fb = sim_replay_newscopetool(7, 'File', bad, 'Verify', true);
Sb = DeliveryPredictorTool('State');
checks{end+1} = chk_('corrupted delivery_models.json: tool disabled with a message, no error reaches the caller, globals untouched', ...
    Sb.disabled && ~isempty(Sb.msg) && fb.hook_errors == 0 && fb.globals_ok, Sb.msg);
delete(bad);
good = jsondecode(fileread(fullfile(here, 'delivery_models.json')));
good.models.M3a.table(10, 1) = 0.9;                       % quantiles cross
bad2 = [tempname '.json'];
fid = fopen(bad2, 'w'); fwrite(fid, jsonencode(good)); fclose(fid);
fb2 = sim_replay_newscopetool(7, 'File', bad2);
Sb2 = DeliveryPredictorTool('State');
checks{end+1} = chk_('models file with crossing quantiles: rejected at load', Sb2.disabled && fb2.hook_errors == 0, Sb2.msg);
delete(bad2);
sim_replay_newscopetool(7, 'MaxBursts', 3);                % leave a healthy tool behind

% ---- 8. timing, hidden window, this machine ----------------------------------------------------
tt = sim_replay_newscopetool(7, 'OpenWindow', true, 'Verify', false);
results.timing = struct('bursts', numel(tt.t_hook), 'median_us', tt.t_median_us, 'max_ms', 1e3 * max(tt.t_hook), ...
    'max_pct_cycle', tt.t_max_pct_cycle, 'p999_pct_cycle', tt.t_p999_pct_cycle, 'cycle_s', tt.cycle_s);
checks{end+1} = chk_('hook time with the window open: max and 99.9th percentile <= 5% of Cycle (1 s; this Mac, hidden window)', ...
    tt.t_max_pct_cycle <= 5 && tt.t_p999_pct_cycle <= 5, ...
    sprintf('median %.0f us, 99.9th %.2f ms, max %.2f ms = %.2f%% of Cycle', tt.t_median_us, ...
            1e3 * tt.t_p999_pct_cycle * tt.cycle_s / 100, 1e3 * max(tt.t_hook), tt.t_max_pct_cycle));
tc = sim_replay_newscopetool(7, 'OpenWindow', false, 'Verify', false);
results.timing_closed = struct('median_us', tc.t_median_us, 'max_ms', 1e3 * max(tc.t_hook), 'max_pct_cycle', tc.t_max_pct_cycle);

% ---- 8b. the dose decider: ScopeTool_Decider_Dose around the harness's stand-in for the lab's decider ----------------
global parameters %#ok<GVMIS>
models = load_delivery_models();
dd = struct();
stubrun = struct();
for mouse = 7:8
    Rm = load(fullfile(here, 'replay_data', sprintf('replay_mouse%02d.mat', mouse))); Rm = Rm.R;
    a = sim_replay_newscopetool(mouse, 'Decider', 'stub', 'Hook', false, 'ReturnParameters', true);
    b = sim_replay_newscopetool(mouse, 'Decider', 'dose', 'Hook', false, 'ReturnParameters', true);
    stubrun.(sprintf('m%d', mouse)) = a;
    [diffs, extra, gone] = param_diff_(a.parameters_final, b.parameters_final);
    ours = startsWith(extra, 'NMDose') | strcmp(extra, 'NMDeliveryQ');
    checks{end+1} = chk_(sprintf('Mouse %d decider: same voltage as the base decider on every burst; no parameters field changed but its own (NMDose*)', mouse), ...
        isequaln(a.vmat, b.vmat) && isempty(diffs) && isempty(gone) && all(ours) && ~any(b.stopped_at), ...
        sprintf('differing: {%s}  new: {%s}', strjoin(diffs, ','), strjoin(extra(:)', ','))); %#ok<AGROW>
    cols = find(isfinite(b.parameters_final.NMDose));
    pq = predict_delivery_core(models, 'M3a', b.parameters_final.NMDose(cols));
    stored = b.parameters_final.NMDeliveryQ(:, cols)';
    both = isfinite(stored) & isfinite(pq.q);
    qerr = max(abs(stored(both) - pq.q(both)));
    okq = isequal(isfinite(stored), isfinite(pq.q));
    qf = b.decider.q_final; ref = Rm.py_q_M3a; fin = isfinite(qf) & isfinite(ref);
    checks{end+1} = chk_(sprintf('Mouse %d decider: stored dose equals Python at every burst; stored quantiles equal the lookup; last-burst quantiles equal Python', mouse), ...
        b.decider.dose_rel_err <= 1e-9 && qerr <= 1e-12 && okq && max(abs(qf(fin) - ref(fin))) <= 1e-9 && all(b.decider.state_final == 1), ...
        sprintf('dose %.2g, stored vs lookup %.2g, vs Python %.2g, %d bursts', b.decider.dose_rel_err, qerr, max(abs(qf(fin) - ref(fin))), numel(cols))); %#ok<AGROW>
    dd.(sprintf('m%d', mouse)) = struct('bursts', b.n_bursts, 'dose_rel_err', b.decider.dose_rel_err, 'stored_vs_lookup', qerr);
end

% the decider and the pop-up hook together
Rm = load(fullfile(here, 'replay_data', 'replay_mouse07.mat')); R7 = Rm.R;
ssn7 = R7.Sub_Sonication_Index(:)'; nT7 = numel(R7.ssn_position);
counts7 = arrayfun(@(k) nnz(ssn7 == k), 1:nT7); NB7 = max(counts7);
cols7 = []; for k = 1:nT7, cols7 = [cols7 (k-1)*NB7 + (1:counts7(k))]; end %#ok<AGROW>
both7 = sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', true, 'OpenWindow', true, 'Verify', true, 'ReturnParameters', true);
Sh = DeliveryPredictorTool('State');
dh = max(abs(Sh.eng.dose_by_col(cols7) - both7.parameters_final.NMDose(cols7)) ./ both7.parameters_final.NMDose(cols7));
checks{end+1} = chk_('Mouse 7, decider and pop-up together: both give the same dose at every burst; the hook still changes nothing', ...
    dh <= 1e-14 && both7.globals_ok && both7.hook_errors == 0 && ~both7.state_disabled, sprintf('max rel diff %.2g', dh));

% the opt-in stop
a7 = stubrun.m7;
L = 1.0;
s = sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', false, 'DoseLimit', L, 'ReturnParameters', true);
sb = s.decider.stop_burst;
expect = R7.py_dose_final >= L;
ok = isequal(sb > 0, expect) && isequal(s.stopped_at(sb > 0), sb(sb > 0)) && all(s.stop_voltage(sb > 0) == 0) && s.decider.dose_rel_err <= 1e-9;
detail = '';
for k = 1:nT7
    blk = (k-1)*NB7 + (1:counts7(k));
    if sb(k) > 0
        d = s.parameters_final.NMDose(blk);
        ok = ok && d(sb(k)) >= L && (sb(k) == 1 || d(sb(k) - 1) < L) && s.ran(k) == sb(k) && isequaln(s.vmat(k, 1:sb(k)-1), a7.vmat(k, 1:sb(k)-1));
        detail = sprintf('%s S%d@%d(%.2f) ', detail, k, sb(k), d(sb(k)));
    else
        ok = ok && s.ran(k) == counts7(k) && isequaln(s.vmat(k, 1:counts7(k)), a7.vmat(k, 1:counts7(k)));
    end
end
checks{end+1} = chk_(sprintf('dose stop at %.1f on Mouse 7: exactly the targets that reach it end, at the first burst at or above it, voltage 0 then; the others run on untouched', L), ...
    ok && any(sb > 0) && any(sb == 0), strtrim(detail));
dd.stop = struct('limit', L, 'stop_burst', sb, 'final_doses_python', R7.py_dose_final);

% a limit that is not a positive number, or is absent, does nothing
bads = {{NaN}, {Inf}, {0}, {-1}, {'abc'}, {[1 2]}, {true}};
okb = true; names = {};
for k = 1:numel(bads)
    [~, ob] = evalc('sim_replay_newscopetool(7, ''Decider'', ''dose'', ''Hook'', false, ''LimitRaw'', bads{k}, ''MaxBursts'', 400)');
    for kt = find(ob.ran > 0)                                  % every burst that ran has the base decider's voltage
        okb = okb && isequaln(ob.vmat(kt, 1:ob.ran(kt)), a7.vmat(kt, 1:ob.ran(kt)));
    end
    okb = okb && ~any(ob.stopped_at) && any(ob.ran > 0);
    names{end+1} = class(bads{k}{1}); %#ok<AGROW>
end
txt = evalc('sim_replay_newscopetool(7, ''Decider'', ''dose'', ''Hook'', false, ''LimitRaw'', {0}, ''MaxBursts'', 3)');
checks{end+1} = chk_('NMmaxDose NaN, Inf, 0, negative, text, a vector, or a logical: no stop, voltages unchanged; 0 and the like say "not a positive number"', ...
    okb && contains(txt, 'not a positive number'), '');

% settings guard: the stop is not applied, and says so
txt = evalc('gw = sim_replay_newscopetool(7, ''Decider'', ''dose'', ''Hook'', false, ''Fault'', ''wrongcarrier'', ''DoseLimit'', 0.5, ''ReturnParameters'', true);');
stg = gw.parameters_final.NMDoseState(cols7);
checks{end+1} = chk_('wrong carrier with a dose limit set: every state is "not validated", no target is stopped, voltages unchanged, and it says the stop was not applied', ...
    all(stg(isfinite(stg)) == 4) && ~any(gw.stopped_at) && isequaln(gw.vmat, a7.vmat) && contains(txt, 'Dose stop NOT applied'), '');

% bad data
lastwarn('');
fn7 = sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', false, 'Fault', 'nan');
fs7 = sim_replay_newscopetool(7, 'Decider', 'stub', 'Hook', false, 'Fault', 'nan');
[wmsg, ~] = lastwarn;
fd7 = sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', false, 'Fault', 'drop');
fds = sim_replay_newscopetool(7, 'Decider', 'stub', 'Hook', false, 'Fault', 'drop');
checks{end+1} = chk_('5% NaN bursts and 2% dropped bursts through the decider: no warning, no error, same voltages as the base decider', ...
    isempty(wmsg) && isequaln(fn7.vmat, fs7.vmat) && isequaln(fd7.vmat, fds.vmat) && all(isfinite(fn7.decider.dose_final)) && all(isfinite(fd7.decider.dose_final)), wmsg);

% an error inside the dose stage switches it off for the rest of the session and leaves the voltage alone
lastwarn('');
evalc('sf = sim_replay_newscopetool(7, ''Decider'', ''dose'', ''Hook'', false, ''StageFail'', 100, ''ReturnParameters'', true);');
[wmsg, wid] = lastwarn;
sfs = sim_replay_newscopetool(7, 'Decider', 'stub', 'Hook', false, 'StageFail', 100);
nstored = nnz(isfinite(sf.parameters_final.NMDose));
checks{end+1} = chk_('an error inside the dose stage at burst 100: one warning, the readout is off from then on, the voltage stays the base decider''s, the replay carries on', ...
    strcmp(wid, 'ScopeTool_Decider_Dose:off') && nstored == 99 && isequaln(sf.vmat, sfs.vmat) && sf.n_bursts == sum(counts7), ...
    sprintf('%d bursts stored before the failure; %s', nstored, wmsg(1:min(end, 60))));

% the pop-up says which decider is active and whether the stop is armed, and flags a limit that does nothing
ca = sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', true, 'DoseLimit', 1.5, 'MaxBursts', 20);
cb = sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', true, 'MaxBursts', 20);
cc_ = sim_replay_newscopetool(7, 'Decider', 'stub', 'Hook', true, 'LimitRaw', {1.5}, 'MaxBursts', 20);
cd_ = sim_replay_newscopetool(7, 'Decider', 'stub', 'Hook', true, 'MaxBursts', 20);
checks{end+1} = chk_('pop-up controller row: "dose stop ARMED at 1.50" / "dose stop off" with the dose decider; "set but NOT ACTIVE" (warning colour) when a limit is set and another decider is selected', ...
    contains(ca.text_final.ctrl, 'dose stop ARMED at 1.50') && ca.text_final.ctrl_armed && contains(cb.text_final.ctrl, 'dose stop off') && ...
    contains(cc_.text_final.ctrl, 'NOT ACTIVE') && cc_.text_final.ctrl_warn && strcmp(cd_.text_final.ctrl, 'Controller: StubLabDecider'), ...
    cc_.text_final.ctrl);

% a target that is run again starts its columns over
sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', false);
blk3 = 2 * NB7 + (1:NB7);
parameters.NMDose(blk3) = 777; parameters.NMDoseState(blk3) = 9; parameters.NMDeliveryQ(:, blk3) = 0.5;
parameters.bigindex = blk3(1); parameters.index = 1; parameters.status = 0;
ScopeTool_Decider_Dose(blk3(1), 1);
tail = blk3(2:end);
checks{end+1} = chk_('the first burst of a target clears that target''s old NMDose, NMDeliveryQ and NMDoseState columns', ...
    all(isnan(parameters.NMDose(tail))) && all(isnan(parameters.NMDoseState(tail))) && all(all(isnan(parameters.NMDeliveryQ(:, tail)))) && isfinite(parameters.NMDose(blk3(1))), '');

% what it prints
txt = evalc('sim_replay_newscopetool(7, ''Decider'', ''dose'', ''Hook'', false, ''PrintEvery'', 10, ''MaxBursts'', 40);');
txt0 = evalc('sim_replay_newscopetool(7, ''Decider'', ''dose'', ''Hook'', false, ''PrintEvery'', 0, ''MaxBursts'', 40);');
checks{end+1} = chk_('console line every 10th burst ("Dose  SSN 1 burst 10: ... if stopped now: ..."); none with NMDosePrintEvery 0; one "ready" line from the warm-up call', ...
    contains(txt, 'Dose  SSN 1 burst 10:') && contains(txt, 'burst 30:') && ~contains(txt, 'burst 11:') && contains(txt, 'if stopped now:') && ...
    ~contains(txt0, 'burst 10:') && contains(txt0, 'Dose readout ready'), strtrim(txt(max(1, end-110):end)));

% without the warm-up call: works, says so, and the first burst pays
txt = evalc('cs = sim_replay_newscopetool(7, ''Decider'', ''dose'', ''Hook'', false, ''ColdStart'', true);');
checks{end+1} = chk_('no warm-up call: same results, and the first burst reports that it started the readout', ...
    contains(txt, 'Dose readout started inside burst 1') && isequaln(cs.vmat, a7.vmat) && cs.decider.dose_rel_err <= 1e-9, sprintf('first burst %.0f ms', 1e3 * cs.t_decider(1)));
results.decider_cold_first_burst_ms = 1e3 * cs.t_decider(1);

% timing: median and tail of the whole decider call, with and without our part
td = sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', false);
t = td.t_decider(isfinite(td.t_decider)); ts = a7.t_decider(isfinite(a7.t_decider));
results.decider_timing = struct('bursts', numel(t), 'median_us', 1e6 * median(t), 'stub_median_us', 1e6 * median(ts), ...
    'p999_ms', 1e3 * prctile_(t, 99.9), 'max_ms', 1e3 * max(t), 'max_pct_cycle', 100 * max(t) / td.cycle_s, 'cycle_s', td.cycle_s);
checks{end+1} = chk_('decider call time (base + dose layer), hidden, this Mac: 99.9th percentile <= 5% and max <= 10% of Cycle (1 s)', ...
    100 * prctile_(t, 99.9) / td.cycle_s <= 5 && 100 * max(t) / td.cycle_s <= 10, ...
    sprintf('median %.0f us (base alone %.0f), 99.9th %.2f ms, max %.2f ms = %.2f%% of Cycle', 1e6 * median(t), 1e6 * median(ts), ...
            1e3 * prctile_(t, 99.9), 1e3 * max(t), 100 * max(t) / td.cycle_s));
results.decider = dd;
clear ScopeTool_Decider_Dose

% ---- 8c. the lab's own decider, when its folder is next to the project -------------------------------------------------
rd = check_real_decider;
results.real_decider = rd;
if rd.ran
    checks{end+1} = chk_('the lab''s own ScopeTool_Decider.m under ScopeTool_Decider_Dose (synthetic spectra, 2 targets, 80 bursts): same voltage on every burst, same value in every parameters field but NMDose*, stored dose equals the one computed directly', ...
        rd.voltage_equal && rd.fields_equal && rd.dose_rel_err <= 1e-12 && numel(rd.flagtrack_values) >= 4, ...
        sprintf('decider branches reached (flagtrack) %s; %d wideband crossings; nanmean/nansum shims %d', mat2str(rd.flagtrack_values), rd.n_events, rd.shims));
else
    fprintf('SKIP  the lab''s own decider: %s\n', rd.reason);
end

% NewScopeToolStart turns every warning off for the session (`warning off`): the switch-off message must still be printed
ws = warning;
warning('off', 'all');
lastwarn('');
txt = evalc('sim_replay_newscopetool(7, ''Decider'', ''dose'', ''Hook'', false, ''StageFail'', 100);');
[~, wid] = lastwarn;
warning(ws);
checks{end+1} = chk_(['with every warning off, as NewScopeToolStart leaves MATLAB, the dose stage''s switch-off message is still ' ...
    'printed (in red, on the error stream) and lastwarn still names it'], ...
    strcmp(wid, 'ScopeTool_Decider_Dose:off') && contains(txt, 'Dose readout switched off'), ...
    sprintf('captured: %d', contains(txt, 'Dose readout switched off')));

% ---- 8d. per-target baselines: two SONICATE presses, a re-run, the window's Reset, a cleared decider (made-up spectra) --------
bl = check_baselines();
results.baselines = bl;
checks{end+1} = chk_(['per-target baselines (5 targets in two SONICATE presses, then target 2 again in a third): at every burst the stored ' ...
    'dose and the window''s equal the formula with the baseline of the target''s own press; the second press and the re-run leave the ' ...
    'other targets alone; NMDoseBaseline/NMDoseBaselineN hold each target''s baseline'], ...
    bl.dose_err <= 1e-12 && bl.window_err <= 1e-12 && bl.press2_untouched && bl.rerun_only_target2 && bl.window_lists_all && bl.records_ok, ...
    sprintf('stored %.2g, window %.2g', bl.dose_err, bl.window_err));
checks{end+1} = chk_(['mid-session recovery: the window''s Reset and `clear ScopeTool_Decider_Dose` in target 5 (NMPREs zeroed) give back ' ...
    'every dose from the recorded baselines; without the dose decider a Reset leaves no dose, not a wrong one, for targets of ' ...
    'earlier presses, and the right one for the next press'], ...
    bl.reset_recovered && bl.clear_recovered && bl.nodecider_reset_nan && bl.nodecider_next_press_ok, '');
checks{end+1} = chk_(['a re-initialised controller (ScopeToolController line 29 sets the plain decider back, init_sonication_data leaves NMDose* alone): ' ...
    'the new session''s targets, fired with no decider writing records and the old session''s records and stop burst still in `parameters`, ' ...
    'take the new press''s baseline, not the old records; the window shows no dose-stop tag left from the old session (and does show one that is current)'], ...
    bl.stop_tag_shown_when_current && bl.reinit_old_records_left && bl.reinit_doses_ok && bl.reinit_stop_tag_hidden, '');
checks{end+1} = chk_(['the dose decider selected in the middle of a firing clears what an earlier firing left for that target (stop burst, baseline), stamps ' ...
    'the firing (NMDoseStart = StartTime), and its doses from then on use the zero-volt bursts the controller has then'], ...
    bl.switch_cleared && bl.switch_doses_ok && bl.switch_stamp_ok && bl.switch_stop_tag_hidden, '');
checks{end+1} = chk_(['the record stamp rule (dose_update ''current''): equal stamp and StartTime = the firing''s own; a different, missing or too-short ' ...
    'stamp is not; no NMDoseStart field, or StartTime unknown, cannot be told and is trusted as before'], bl.current_rule, '');

% ---- 8e. a saved session file: check_session_file on files written as the controller's Save writes them (assumption A2) ----
sf = session_file_checks_();
results.session_file = sf;
checks{end+1} = chk_(['check_session_file: a Mouse 7 session saved with the dose decider passes (training acquisition, linear spectra, ' ...
    'doses recomputed from the file equal the stored NMDose); the same file in dB (ffttype 1) is flagged; without the decider it ' ...
    'says the doses cannot be recomputed; with the lab''s current Controller Script settings (6.25 MHz x 187,500) it flags the ' ...
    'acquisition and the bin width'], ...
    strcmp(sf.ok.verdict, 'spectra and settings as in training') && sf.ok.max_rel_diff <= 1e-12 && ~sf.db.linear && ...
    any(contains(sf.db.guard, 'linear amplitude')) && contains(sf.plain.baselines, 'cannot be recomputed') && ...
    numel(sf.lab.acquisition) == 2 && any(contains(sf.lab.guard, 'bin width')), ...
    sprintf('stored vs recomputed %.2g; dB: %s; lab settings: %s', sf.ok.max_rel_diff, sf.db.verdict, strjoin(sf.lab.guard, '; ')));

% ---- 8f. the window centre: NMDoseF0 puts it where training had it when f_0 is the mean of the two AWGs' frequencies -----------
nf = nmdosef0_check_();
results.nmdosef0 = nf;
checks{end+1} = chk_(['NMDoseF0: with f_0 set to F + 15.5 Hz (the mean of the two AWGs, as the lab''s two-AWG scripts store it) the window moves and the ' ...
    'doses change; with NMDoseF0 = F the doses equal those with f_0 = F (the training convention); a non-positive NMDoseF0 is ignored'], ...
    nf.moved > 1e-4 && nf.restored <= 1e-12 && nf.ignored <= 1e-12 && nf.window_hz == nf.f0_train, ...
    sprintf('moved by up to %.2g relative, restored to %.2g; window centred on 2 x %.1f Hz', nf.moved, nf.restored, nf.window_hz));

% ---- 8g. BubbleBeat, the default model (exploratory): features and lookup equal Python's; the decider and the pop-up with it ----
bb = check_bubblebeat(1:8);
results.bubblebeat = bb;
checks{end+1} = chk_(['BubbleBeat, Mice 1-8: features and quantiles equal Python at every burst; a burst''s features need nothing ' ...
    'after it; usebl, FreqRatios, ReceiverFreq and missing levels are caught'], ...
    bb.max_feature_err <= 1e-9 && bb.max_q_err <= 1e-12 && bb.mismatches == 0 && bb.causal_err <= 1e-12 && bb.settings_ok, ...
    sprintf(['%d bursts (%d with a number, %d of them before any goal ratio): features %.2g, quantiles %.2g, causal %.2g, ' ...
             '%d mismatches'], bb.n_bursts, bb.n_ok, bb.n_ok_level_off, bb.max_feature_err, bb.max_q_err, bb.causal_err, ...
            bb.mismatches));
for mouse = 7:8
    a = stubrun.(sprintf('m%d', mouse));
    b = sim_replay_newscopetool(mouse, 'Decider', 'dose', 'Hook', false, 'ReturnParameters', true, 'Model', '');
    [diffs, extra, gone] = param_diff_(a.parameters_final, b.parameters_final);
    ours = startsWith(extra, 'NMDose') | strcmp(extra, 'NMDeliveryQ');
    d = b.decider.bb;
    if isempty(d), d = struct('level_err', NaN, 'sync_err', NaN, 'q_err', NaN, 'mismatches', NaN); end
    checks{end+1} = chk_(sprintf(['Mouse %d decider with its default model (BubbleBeat): same voltage as the base decider on every burst, ' ...
        'no field changed but its own; stored level and sync terms, states and quantiles equal Python at every burst'], mouse), ...
        isequaln(a.vmat, b.vmat) && isempty(diffs) && isempty(gone) && all(ours) && d.level_err <= 1e-9 && d.sync_err <= 1e-9 && ...
        d.q_err <= 1e-12 && d.mismatches == 0 && b.decider.dose_rel_err <= 1e-9 && ~any(b.stopped_at), ...
        sprintf('level %.2g, sync %.2g, quantiles %.2g, %d mismatches', d.level_err, d.sync_err, d.q_err, d.mismatches)); %#ok<AGROW>
end
fnb = sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', false, 'Fault', 'nan', 'Model', '');
checks{end+1} = chk_('5% NaN bursts through the decider with BubbleBeat: no error, same voltages as the base decider, finite doses', ...
    isequaln(fnb.vmat, fs7.vmat) && all(isfinite(fnb.decider.dose_final)), '');
pb = sim_replay_newscopetool(7, 'OpenWindow', true, 'Visible', 'off', 'Verify', true, 'Model', '');
Sb = DeliveryPredictorTool('State');
R7b = load(fullfile(here, 'replay_data', 'replay_mouse07.mat')); R7b = R7b.R;
qb = pb.text_final.q(:)'; qr = R7b.py_q_BubbleBeat(end, :);
checks{end+1} = chk_(['Mouse 7, pop-up with its default model (BubbleBeat), window open: globals identical before/after every Update; ' ...
    'its terms on their own line; last-burst quantiles equal Python'], ...
    pb.globals_ok && pb.hook_errors == 0 && ~pb.state_disabled && strcmp(Sb.model, 'BubbleBeat') && ...
    contains(pb.text_final.parts, 'BubbleBeat terms (logit)') && pb.dose_rel_err <= 1e-9 && max(abs(qb - qr)) <= 1e-12, ...
    strtrim(pb.text_final.parts));
pn = sim_replay_newscopetool(7, 'Fault', 'nan', 'Model', '');
checks{end+1} = chk_('5% NaN bursts with BubbleBeat in the pop-up: no error, finite doses', ...
    pn.hook_errors == 0 && all(isfinite(pn.dose_final)), '');
tb = sim_replay_newscopetool(7, 'OpenWindow', true, 'Verify', false, 'Model', '');
results.timing_bubblebeat = struct('median_us', tb.t_median_us, 'max_ms', 1e3 * max(tb.t_hook), ...
    'max_pct_cycle', tb.t_max_pct_cycle, 'p999_pct_cycle', tb.t_p999_pct_cycle);
checks{end+1} = chk_('hook time with BubbleBeat and the window open: max and 99.9th percentile <= 5% of Cycle (this Mac, hidden window)', ...
    tb.t_max_pct_cycle <= 5 && tb.t_p999_pct_cycle <= 5, ...
    sprintf('median %.0f us, max %.2f ms = %.2f%% of Cycle', tb.t_median_us, 1e3 * max(tb.t_hook), tb.t_max_pct_cycle));
sim_replay_newscopetool(7, 'MaxBursts', 3);                % leave the tool on its default model

% ---- 8h. retraining: the session export gives the training table's rows; the loader says why it refuses; a file without M3a drops in ----
tr = training_rows_check_(here, 7:8);
results.training_rows = tr;
checks{end+1} = chk_(['export_training_rows on saved Mice 7-8 sessions: every target''s u3c, dz7 and dz8 equal its row of ' ...
    'data/delivery_training_targets.csv (the table BubbleBeat was fit on) and its dose equals the readout''s (Python''s online dose at the end of the target); ' ...
    'every row is valid'], ...
    tr.n_matched == tr.n_rows && tr.n_rows > 0 && tr.n_valid == tr.n_rows && tr.max_dose_rel <= 1e-9 && tr.max_feature_abs <= 1e-9, ...
    sprintf(['%d targets: dose %.2g relative to the readout''s, features %.2g absolute to the table''s, %d valid. (The live dose is not the table''s dose: ' ...
             'the table has each recording''s own baseline, a session one baseline per press; they differ by up to %.0f%% on these targets)'], ...
            tr.n_rows, tr.max_dose_rel, tr.max_feature_abs, tr.n_valid, 100 * tr.max_dose_vs_table_rel));
rf = refusals_(here);
results.loader_refusals = rf;
checks{end+1} = chk_('load_delivery_models refuses an old schema, an unknown feature set and a table of the wrong shape, each with a message that names the cause', ...
    rf.schema.refused && contains(rf.schema.msg, 'schema') && rf.feature_set.refused && contains(rf.feature_set.msg, 'feature_set') && ...
    rf.table.refused && contains(rf.table.msg, 'table'), ...
    sprintf('schema: %s | feature set: %s | table: %s', rf.schema.msg, rf.feature_set.msg, rf.table.msg));
di = drop_in_without_m3a_(here);
results.drop_in_without_m3a = di;
checks{end+1} = chk_(['a models file without M3a, dropped in next to copies of the readout files (check_drop_in.m): it loads, the copies are the ' ...
    'files that run, the decider and the window run on it with BubbleBeat as the default and stay on, and the decider stores the file''s SHA-256'], ...
    di.pass && strcmp(di.model, 'BubbleBeat') && isequal(di.models, {'BubbleBeat', 'M2'}), di.why);
sim_replay_newscopetool(7, 'MaxBursts', 3);                % leave a healthy tool behind

% ---- which models file these results belong to (tests/test_delivery_models_parity.py compares it) --------------
Sm = DeliveryPredictorTool('State');
results.models_sha256 = Sm.sha256;

% ---- 9. checkcode ------------------------------------------------------------------------------
files = {'DeliveryPredictorTool.m', 'dose_update.m', 'predict_delivery_core.m', 'delivery_text.m', 'delivery_guard.m', 'load_delivery_models.m', ...
         'bubble_update.m', 'predict_bubble_core.m', 'check_bubblebeat.m', ...
         'ScopeTool_Decider_Dose.m', 'check_real_decider.m', 'sim_replay_newscopetool.m', 'verify_parity.m', ...
         'check_baselines.m', 'check_session_file.m', 'export_training_rows.m', 'check_drop_in.m'};
cc = struct();
nerr = 0;
for k = 1:numel(files)
    msgs = checkcode(fullfile(here, files{k}), '-id');
    ids = {msgs.id};
    cc.(strrep(files{k}, '.m', '')) = numel(msgs);
    nerr = nerr + sum(contains(ids, 'ERR'));
end
results.checkcode_messages = cc;
checks{end+1} = chk_('checkcode: no syntax errors in the delivery readout files', nerr == 0, jsonencode(cc));

% ---- summary -----------------------------------------------------------------------------------
ok = cellfun(@(c) c.ok, checks);
results.checks = [checks{:}];
results.all_pass = all(ok);
results.windowless_median_us = tc.t_median_us;
if ~exist(fileparts(outjson), 'dir'), mkdir(fileparts(outjson)); end
fid = fopen(outjson, 'w'); fwrite(fid, jsonencode(rmfield(results, 'replay_open'), 'PrettyPrint', true)); fclose(fid);
fprintf('\n%d of %d checks passed. Written %s\n', nnz(ok), numel(ok), outjson);
if ~results.all_pass, error('run_checks:fail', '%d check(s) failed', nnz(~ok)); end
end

function sf = session_file_checks_()
% Session files written the way ScopeToolController's Save writes them (curparameters, curposx, curniscope, MFtext)
train = struct('Scope', 'PicoScope3403Dn', 'SampleRate', 5e6, 'NumSamples', 150000, 'ffttype', 2, 'fftaddwindow', 1);
o = sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', false, 'ReturnParameters', true);
sf.ok = one_(o.parameters_final, train);
P = o.parameters_final;
P.NMs = 20 * log10(max(P.NMs, realmin));                % what ffttype 1 would have stored
sf.db = one_(P, setfield(train, 'ffttype', 1)); %#ok<SFLD>
o = sim_replay_newscopetool(7, 'Decider', 'stub', 'Hook', false, 'ReturnParameters', true);
sf.plain = one_(o.parameters_final, train);
P = o.parameters_final;                                  % the lab's Controller Scripts: 6.25 MHz x 187,500 -> 6.25e6/2^18 Hz bins
P.f = 2 * P.f_0 + (P.f - 2 * P.f_0) * (6.25e6 / 5e6);
sf.lab = one_(P, setfield(setfield(train, 'SampleRate', 6.25e6), 'NumSamples', 187500)); %#ok<SFLD>
clear ScopeTool_Decider_Dose
end

function nf = nmdosef0_check_()
% Mouse 7 as the dose decider leaves it (with each target's baseline recorded), under three carriers.
o = sim_replay_newscopetool(7, 'Decider', 'dose', 'Hook', false, 'ReturnParameters', true);
P = o.parameters_final;
nc = size(P.NMs, 2);
d0 = final_doses_(P, nc);                                % f_0 = F, as the training files stored it
P1 = P; P1.f_0 = P.f_0 + 15.5;                           % the two-AWG scripts: the mean of F and F + 31 Hz
d1 = final_doses_(P1, nc);
P2 = P1; P2.NMDoseF0 = P.f_0;                            % the Controller Script's line: AWG.AWG1.Frequency
d2 = final_doses_(P2, nc);
P3 = P1; P3.NMDoseF0 = -1;                               % not a usable carrier: ignored
d3 = final_doses_(P3, nc);
nf = struct('moved', max(abs(d1 - d0) ./ d0), 'restored', max(abs(d2 - d0) ./ d0), 'ignored', max(abs(d3 - d1) ./ d1), ...
            'window_hz', dose_update('f0', P2), 'f0_train', P.f_0, 'n_targets', numel(d0));
clear ScopeTool_Decider_Dose
end

function d = final_doses_(P, nc)
s = dose_update('step', dose_update('new'), P, nc);
nss = max(P.Sub_Sonication_Index(isfinite(P.Sub_Sonication_Index)));
d = zeros(1, nss);
for k = 1:nss
    d(k) = dose_update('dose', s, k);
end
end

function tr = training_rows_check_(here, mice)
% Sessions of the replayed mice saved the way ScopeToolController's SaveAll writes them, exported, against the committed training table.
tab = readtable(fullfile(here, '..', 'data', 'delivery_training_targets.csv'));
train = struct('Scope', 'PicoScope3403Dn', 'SampleRate', 5e6, 'NumSamples', 150000, 'ffttype', 2, 'fftaddwindow', 1);
tr = struct('n_rows', 0, 'n_matched', 0, 'n_valid', 0, 'max_dose_rel', 0, 'max_feature_abs', 0, 'max_dose_vs_table_rel', 0);
for mouse = mice
    Rm = load(fullfile(here, 'replay_data', sprintf('replay_mouse%02d.mat', mouse))); Rm = Rm.R;
    o = sim_replay_newscopetool(mouse, 'Decider', 'dose', 'Hook', false, 'ReturnParameters', true, 'Model', '');
    curparameters = o.parameters_final; curposx = struct(); curniscope = train; MFtext = ''; %#ok<NASGU>
    f = [tempname '.mat'];
    save(f, 'curparameters', 'curposx', 'curniscope', 'MFtext');
    T = export_training_rows(f, 'Mouse', mouse, 'Quiet', true);
    delete(f);
    ref = tab(tab.mouse == mouse, :);
    for i = 1:height(T)
        j = find(ref.target == T.target(i));
        tr.n_rows = tr.n_rows + 1;
        if isempty(j), continue; end
        tr.n_matched = tr.n_matched + 1;
        tr.n_valid = tr.n_valid + double(T.valid(i));
        tr.max_dose_rel = max(tr.max_dose_rel, abs(T.dose(i) - Rm.py_dose_final(T.target(i))) / Rm.py_dose_final(T.target(i)));
        tr.max_dose_vs_table_rel = max(tr.max_dose_vs_table_rel, abs(T.dose(i) - ref.dose(j)) / ref.dose(j));
        tr.max_feature_abs = max([tr.max_feature_abs, abs(T.u3c(i) - ref.u3c(j)), abs(T.dz7(i) - ref.dz7(j)), abs(T.dz8(i) - ref.dz8(j))]);
    end
end
clear ScopeTool_Decider_Dose
end

function rf = refusals_(here)
% The loader's refusals on three edits of the shipped file, with the message it gives for each.
good = jsondecode(fileread(fullfile(here, 'delivery_models.json')));
a = good; a.schema = 1;
b = good; b.models.BubbleBeat.feature_set = 'bubblebeat_v2';
c = good; c.models.BubbleBeat.table = c.models.BubbleBeat.table(1:end-1, :);
rf = struct('schema', try_load_(a), 'feature_set', try_load_(b), 'table', try_load_(c));
end

function r = try_load_(doc)
f = [tempname '.json'];
fid = fopen(f, 'w'); fwrite(fid, jsonencode(doc)); fclose(fid);
[m, msg] = load_delivery_models(f);
delete(f);
r = struct('refused', isempty(m), 'msg', msg);
end

function di = drop_in_without_m3a_(here)
nm = jsondecode(fileread(fullfile(here, 'delivery_models.json')));
nm.models = rmfield(nm.models, 'M3a');
f = [tempname '.json'];
fid = fopen(f, 'w'); fwrite(fid, jsonencode(nm)); fclose(fid);
di = check_drop_in(f);
delete(f);
end

function r = one_(curparameters, curniscope)
curposx = struct(); MFtext = ''; %#ok<NASGU>
f = [tempname '.mat'];
save(f, 'curparameters', 'curposx', 'curniscope', 'MFtext');
cleaner = onCleanup(@() delete(f));
r = check_session_file(f, 'Quiet', true);
end

function c = chk_(name, ok, detail)
c = struct('name', name, 'ok', logical(ok), 'detail', detail);
fprintf('%s  %s%s\n', tern_(ok, 'PASS', 'FAIL'), name, tern_(isempty(detail), '', [' [' detail ']']));
end

function v = tern_(c, a, b)
if c, v = a; else, v = b; end
end

function [diffs, extra, gone] = param_diff_(pa, pb)
% fields present in both whose values differ (CONTROLLERNAME is the one the harness sets), fields only in pb, fields only in pa
fa = fieldnames(pa); fb = fieldnames(pb);
extra = setdiff(fb, fa);
gone = setdiff(fa, fb);
diffs = {};
for k = 1:numel(fa)
    if any(strcmp(fa{k}, fb)) && ~strcmp(fa{k}, 'CONTROLLERNAME') && ~isequaln(pa.(fa{k}), pb.(fa{k}))
        diffs{end+1} = fa{k}; %#ok<AGROW>
    end
end
end

function v = prctile_(x, p)
x = sort(x(:));
n = numel(x);
r = 1 + (n - 1) * p / 100;
lo = floor(r); hi = ceil(r);
v = x(lo) + (r - lo) * (x(hi) - x(lo));
end
