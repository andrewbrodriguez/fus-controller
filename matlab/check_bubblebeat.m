function out = check_bubblebeat(mice)
%CHECK_BUBBLEBEAT  BubbleBeat's MATLAB features and lookup against Python's, burst by burst, on the replay files.
%
%   out = check_bubblebeat()          Mice 1-8 (replay_data/replay_mouseNN.mat, scripts/export_replay_mat.py)
%   out = check_bubblebeat(7)
%
%   For every burst of each replayed session: bubble_update.m against fus.bubble (the py_bb_* fields), and
%   predict_bubble_core.m at the session dose against Python's quantiles and statuses (py_q_bb_by_burst,
%   py_status_bb_by_burst). Then that the features at a burst need nothing after it (bubble_update called with big = that
%   burst), and that the settings BubbleBeat was not fit on are caught. Called by run_checks.m.
%
%   out.max_feature_err   largest |MATLAB - Python| over shift, level, sync, u3c, dz7, dz8
%   out.max_q_err         largest quantile difference where both are numbers
%   out.mismatches        bursts where on/off flags, n_valid, in_range, statuses or the NaN pattern differ (want 0)
%   out.causal_err        largest difference between the features at burst j from columns 1..j and from all columns
%   out.settings_ok       usebl on, FreqRatios, ReceiverFreq and missing levels each give one problem text
%   out.n_ok_level_off    bursts with a number while no target had a goal ratio yet (level term 0, the training
%                         mean; the band then assumes a level that is not known yet). Reported, not a pass condition

here = fileparts(mfilename('fullpath'));
if nargin < 1, mice = 1:8; end
models = load_delivery_models();
mm = models.models.BubbleBeat;
out = struct('mice', mice, 'n_bursts', 0, 'max_feature_err', 0, 'max_q_err', 0, 'mismatches', 0, 'causal_err', 0, ...
             'n_ok', 0, 'n_ok_level_off', 0, 'settings_ok', false);
names = {'ok', 'below_range', 'above_range', 'no_dose', 'out_of_range'};   % Python's codes 0..4
for mouse = mice
    R = load(fullfile(here, 'replay_data', sprintf('replay_mouse%02d.mat', mouse))); R = R.R;
    P = struct('Sub_Sonication_Index', R.Sub_Sonication_Index, 'NMCavH2', R.NMCavH2, 'NMCavWB', R.NMCavWB, ...
               'NMgoalsSSN', R.NMgoalsSSN, 'FreqRatios', R.FreqRatios, 'ReceiverFreq', R.ReceiverFreq, 'usebl', R.usebl);
    n = numel(R.Sub_Sonication_Index);
    F = bubble_update(P, n, mm);
    out.n_bursts = out.n_bursts + n;
    e = [abs(F.shift - R.py_bb_shift), abs(F.level - R.py_bb_level), abs(F.sync - R.py_bb_sync), ...
         abs(F.dz7 - R.py_bb_dz7), abs(F.dz8 - R.py_bb_dz8)];
    fu = isfinite(F.u3c);
    out.mismatches = out.mismatches + nnz(fu ~= isfinite(R.py_bb_u3c));
    e = [e, abs(F.u3c(fu) - R.py_bb_u3c(fu))]; %#ok<AGROW>
    out.max_feature_err = max([out.max_feature_err, e]);
    out.mismatches = out.mismatches + nnz(F.sync_on ~= logical(R.py_bb_sync_on)) + nnz(F.level_on ~= logical(R.py_bb_level_on)) ...
        + nnz(F.in_range ~= logical(R.py_bb_in_range)) + nnz(F.n_valid ~= R.py_bb_n_valid);
    % the lookup at the session's dose
    p = predict_bubble_core(models, 'BubbleBeat', R.py_dose_by_burst, F.shift, F.in_range);
    want = names(R.py_status_bb_by_burst + 1);
    out.mismatches = out.mismatches + nnz(~strcmp(p.status(:), want(:)));
    pq = R.py_q_bb_by_burst;
    out.mismatches = out.mismatches + nnz(isfinite(p.q) ~= isfinite(pq));
    b = isfinite(p.q) & isfinite(pq);
    if any(b(:)), out.max_q_err = max(out.max_q_err, max(abs(p.q(b) - pq(b)))); end
    out.n_ok = out.n_ok + nnz(strcmp(p.status, 'ok'));
    out.n_ok_level_off = out.n_ok_level_off + nnz(strcmp(p.status(:), 'ok') & ~F.level_on(:));
    % causal: the decider's call at burst j sees columns 1..j only
    for j = unique(round(linspace(1, n, 40)))
        Fj = bubble_update(P, j, mm);
        d = [Fj.shift(j) - F.shift(j), Fj.level(j) - F.level(j), Fj.sync(j) - F.sync(j), Fj.dz7(j) - F.dz7(j), ...
             Fj.dz8(j) - F.dz8(j)];
        out.causal_err = max([out.causal_err, abs(d)]);
        out.mismatches = out.mismatches + (Fj.sync_on(j) ~= F.sync_on(j)) + (Fj.level_on(j) ~= F.level_on(j)) + ...
            (Fj.in_range(j) ~= F.in_range(j)) + (Fj.n_valid(j) ~= F.n_valid(j));
    end
end
% the settings the levels depend on
R = load(fullfile(here, 'replay_data', sprintf('replay_mouse%02d.mat', mice(1)))); R = R.R;
P = struct('Sub_Sonication_Index', R.Sub_Sonication_Index, 'NMCavH2', R.NMCavH2, 'NMCavWB', R.NMCavWB, ...
           'NMgoalsSSN', R.NMgoalsSSN, 'FreqRatios', R.FreqRatios, 'ReceiverFreq', R.ReceiverFreq, 'usebl', R.usebl);
ok = isempty(bubble_update(P, 10, mm).problems);
Q = P; Q.usebl = 1;              ok = ok && one_(bubble_update(Q, 10, mm), 'usebl');
Q = P; Q.FreqRatios = [3 2];     ok = ok && one_(bubble_update(Q, 10, mm), 'FreqRatios');
Q = P; Q.ReceiverFreq = 0.66e6;  ok = ok && one_(bubble_update(Q, 10, mm), 'ReceiverFreq');
Q = rmfield(P, 'NMCavWB');       ok = ok && one_(bubble_update(Q, 10, mm), 'NMCavWB');
out.settings_ok = ok;
end

function tf = one_(F, word)
tf = isscalar(F.problems) && contains(F.problems{1}, word);
end
