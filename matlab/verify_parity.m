function res = verify_parity(outcsv, mice)
%VERIFY_PARITY  MATLAB dose and prediction against the Python engine, on the replayed sessions of Mice 1-8.
%
%   res = verify_parity                      writes ../results/online_dose/matlab_parity_out.csv
%   res = verify_parity('out.csv', 7:8)
%
%   For every recording of the mice: the dose after its last burst (dose_update, session baseline), and the M3a and M2
%   predictive quantiles at that dose (predict_delivery_core), plus the session-table text the tool prints. The replay
%   files carry Python's answers (scripts/export_replay_mat.py); tests/test_delivery_models_parity.py repeats the
%   comparison from the CSV with the Python engine itself.
%
%   Criteria (local-simulation-spec section 8): dose relative error <= 1e-9, quantile absolute error <= 1e-9
%   (fractions), identical status. Errors out when one fails.

here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(outcsv), outcsv = fullfile(here, '..', 'results', 'online_dose', 'matlab_parity_out.csv'); end
if nargin < 2, mice = 1:8; end
tol_dose = 1e-9; tol_q = 1e-9;
models = jsondecode(fileread(fullfile(here, 'delivery_models.json')));
status_names = {'ok', 'below_range', 'above_range', 'no_dose'};
if ~exist(fileparts(outcsv), 'dir'), mkdir(fileparts(outcsv)); end
fid = fopen(outcsv, 'w');
cleaner = onCleanup(@() fclose(fid));
fprintf(fid, ['mouse,ssn,position,recording,bursts,dose,B,m3a_status,m3a_q05,m3a_q25,m3a_q50,m3a_q75,m3a_q95,' ...
              'm2_status,m2_q05,m2_q25,m2_q50,m2_q75,m2_q95,m3a_table_text\n']);
res = struct('n_recordings', 0, 'max_dose_rel_err', 0, 'max_q_abs_err', 0, 'status_mismatch', 0, 'max_by_burst_rel_err', 0);
for mouse = mice
    L = load(fullfile(here, 'replay_data', sprintf('replay_mouse%02d.mat', mouse)));
    R = L.R;
    P = struct('NMs', R.NMs, 'NMPREs', R.NMPREs, 'NMpresonication_N', R.DummyBursts, 'f', R.f, 'f_0', R.f_0, ...
               'Sub_Sonication_Index', R.Sub_Sonication_Index, 'Burst_Number', R.Burst_Number);
    nT = numel(R.ssn_position);
    first_end = nnz(R.Sub_Sonication_Index == 1);
    s = dose_update('new');
    nb = size(R.NMs, 2);
    for j = 1:nb
        Q = P;
        if j > first_end, Q.NMPREs = zeros(size(R.NMPREs)); end   % the controller zeroes NMPREs after the first target
        s = dose_update('step', s, Q, j);
    end
    res.max_by_burst_rel_err = max(res.max_by_burst_rel_err, max(abs(s.dose_by_col - R.py_dose_by_burst) ./ R.py_dose_by_burst));
    % the session table text, from the tool itself (replayed with the window closed)
    o = sim_replay_newscopetool(mouse, 'Verify', false);
    rows = o.text_final.table;
    for k = 1:nT
        [d, n] = dose_update('dose', s, k);
        res.n_recordings = res.n_recordings + 1;
        res.max_dose_rel_err = max(res.max_dose_rel_err, abs(d - R.py_dose_final(k)) / R.py_dose_final(k));
        vals = struct();
        for m = {'M3a', 'M2'}
            p = predict_delivery_core(models, m{1}, d);
            vals.(m{1}) = p;
            want = status_names{R.(['py_status_' m{1}])(k) + 1};
            if ~strcmp(p.status, want), res.status_mismatch = res.status_mismatch + 1; end
            if strcmp(p.status, 'ok')
                res.max_q_abs_err = max(res.max_q_abs_err, max(abs(p.q - R.(['py_q_' m{1}])(k, :))));
            end
        end
        txt = strtrim(rows{k + 1});
        txt = regexprep(txt, '^>?\s*S\d+\s+\d+\s+\S+\s+\S+\s+', '');   % what follows SSN, bursts, dose, events
        fprintf(fid, '%d,%d,%d,%s,%d,%.17g,%.17g,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%s,%.17g,%.17g,%.17g,%.17g,%.17g,"%s"\n', ...
                mouse, k, R.ssn_position(k), R.ssn_recording{k}, n, d, s.B, vals.M3a.status, vals.M3a.q, ...
                vals.M2.status, vals.M2.q, txt);
    end
end
fprintf('verify_parity: %d recordings, dose rel err %.3g (burst by burst %.3g), quantile abs err %.3g, status mismatches %d\n', ...
        res.n_recordings, res.max_dose_rel_err, res.max_by_burst_rel_err, res.max_q_abs_err, res.status_mismatch);
if res.max_dose_rel_err > tol_dose || res.max_by_burst_rel_err > tol_dose || res.max_q_abs_err > tol_q || res.status_mismatch > 0
    error('verify_parity:fail', 'parity criteria not met');
end
end
