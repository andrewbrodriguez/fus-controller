function rep = check_session_file(file, varargin)
%CHECK_SESSION_FILE  One session file NewScopeTool saved: are its spectra and settings what the dose models were fit on?
%
%   rep = check_session_file('C:\Nathan\data\20261215\data_....mat')     prints a report and returns it
%   rep = check_session_file(file, 'Quiet', true)                        returns it only
%
%   Reads what the controller's Save writes (curparameters and curniscope; ScopeToolController, case 'Save') and checks:
%     1. the scope and its FFT. Every training recording (145 of them, 24 mice: results/online_dose/acquisition_settings.csv)
%        came from a PicoScope 3403D with ffttype 2 and fftaddwindow 1, sampled at 5 MHz for 150,000 samples. Its spectrum is
%        computed in MATLAB (Devices/PicoScope3403Dn/MyniScopeReadFFTnew.m: periodic Hann window, FFT padded to 2^18,
%        divided by the record length, times sqrt(2), abs): a linear amplitude with 19.07 Hz bins. ffttype 1 would be dB,
%        3 phase; another sample rate or record length changes the bin width and with it the 41-bin window the dose sums.
%     2. the spectra: finite and never negative, as a linear amplitude must be (dB values are mostly negative)
%     3. the readout's settings check (delivery_guard: carrier, bin width, zero-volt bursts, interleaving, FFT type)
%     4. the doses. The controller zeroes NMPREs before every target, so a file saved after a later target holds no
%        zero-volt spectra; the doses can be recomputed exactly only from the baselines ScopeTool_Decider_Dose stores
%        (NMDoseBaseline). With them, every target's dose is recomputed from the file's own columns and compared with the
%        NMDose it stored. Only the targets whose stored fields are stamped for their own firing (NMDoseStart equals
%        StartTime) are compared: a target fired under another decider (the controller's Initialize sets the plain one
%        back) has no stored dose of its own, whatever an earlier firing left in the file (rep.other_decider lists them).
%   A file saved with 'Save' (one location) keeps that target's NMs only: checks 1-3 run, 4 does not.
%   It changes nothing. Needs the readout's files on the path (dose_update.m, delivery_guard.m, load_delivery_models.m,
%   delivery_models.json); base MATLAB only. Spec: docs/newscopetool-integration/integration-spec.md, assumption A2.

opt = struct('Quiet', false, 'ModelsFile', '');
for k = 1:2:numel(varargin), opt.(varargin{k}) = varargin{k+1}; end
L = load(file);
if isfield(L, 'curparameters'), P = L.curparameters;
elseif isfield(L, 'parameters'), P = L.parameters;
else, error('check_session_file:file', '%s holds neither curparameters nor parameters', file);
end
scope = struct();
if isfield(L, 'curniscope'), scope = L.curniscope; elseif isfield(L, 'niscope'), scope = L.niscope; end

TRAIN = struct('Scope', 'PicoScope3403Dn', 'SampleRate', 5e6, 'NumSamples', 150000, 'ffttype', 2, 'fftaddwindow', 1);
rep = struct('file', file, 'scope', '', 'sample_rate', NaN, 'num_samples', NaN, 'ffttype', NaN, 'fftaddwindow', NaN, ...
             'f0_khz', P.f_0 / 1e3, 'dose_f0_khz', dose_update('f0', P) / 1e3, 'df_hz', P.f(2) - P.f(1), ...
             'acquisition', {{}}, 'one_location', false, ...
             'targets', zeros(1, 0), 'bursts', zeros(1, 0), 'negative', 0, 'nonfinite', 0, 'linear', false, ...
             'baselines', '', 'dose', zeros(1, 0), 'stored_dose', zeros(1, 0), 'max_rel_diff', NaN, 'other_decider', zeros(1, 0), 'guard', {{}}, ...
             'verdict', '');
fn = {'Scope', 'scope'; 'SampleRate', 'sample_rate'; 'NumSamples', 'num_samples'; 'ffttype', 'ffttype'; 'fftaddwindow', 'fftaddwindow'};
for k = 1:size(fn, 1)
    if isfield(scope, fn{k, 1}), rep.(fn{k, 2}) = scope.(fn{k, 1}); end
end

% ---- 1. the scope and its FFT, against the training acquisition ---------------------------------------------------
for k = 1:size(fn, 1)
    have = rep.(fn{k, 2}); want = TRAIN.(fn{k, 1});
    if (ischar(want) && ~strcmp(have, want)) || (isnumeric(want) && ~isequal(have, want))
        if ischar(want), hs = char(have); if isempty(hs), hs = 'not in the file'; end, ws = want;
        else, hs = num2str(have); ws = num2str(want);
        end
        rep.acquisition{end+1} = sprintf('niscope.%s is %s (training: %s)', fn{k, 1}, hs, ws);
    end
end

% ---- 2. the spectra --------------------------------------------------------------------------------------------
ssn = P.Sub_Sonication_Index(:)';
rep.one_location = size(P.NMs, 2) ~= numel(ssn);
X = P.NMs;
if ~rep.one_location
    used = isfinite(ssn) & ssn >= 1;
    X = P.NMs(:, used);
    rep.targets = unique(round(ssn(used)));
    rep.bursts = arrayfun(@(k) nnz(round(ssn) == k), rep.targets);
end
Z = zeros(size(X, 1), 0);
if isfield(P, 'NMPREs') && isfield(P, 'NMpresonication_N') && P.NMpresonication_N > 0
    Z = P.NMPREs(:, 1:min(P.NMpresonication_N, size(P.NMPREs, 2)));
end
rep.negative = nnz(X < 0) + nnz(Z < 0);
rep.nonfinite = nnz(~isfinite(X)) + nnz(~isfinite(Z));
rep.linear = rep.negative == 0 && (isnan(rep.ffttype) || rep.ffttype == 2) && any(X(:) > 0);

% ---- 3. the readout's settings check ------------------------------------------------------------------------------
if isempty(opt.ModelsFile), models = load_delivery_models(); else, models = load_delivery_models(opt.ModelsFile); end
nb = 0;
if isfield(P, 'NMDoseBaselineN') && any(P.NMDoseBaselineN > 0), nb = max(P.NMDoseBaselineN);
elseif isfield(P, 'NMpresonication_N'), nb = P.NMpresonication_N;
end
rep.guard = delivery_guard(models, P, struct('n_baseline', nb, 'err', ''), [], scope);

% ---- 4. the doses ---------------------------------------------------------------------------------------------------
[~, i0] = min(abs(P.f(:) - 2 * dose_update('f0', P)));   % NMDoseF0 if the session set it, as the readout did
W = (i0 - 20):(i0 + 20);
own = false(1, numel(rep.targets));                    % targets whose record in the file is the one written for their own firing
for q = 1:numel(rep.targets)
    k = rep.targets(q);
    own(q) = isfield(P, 'NMDoseBaseline') && isnumeric(P.NMDoseBaseline) && k <= numel(P.NMDoseBaseline) && ...
             isfinite(P.NMDoseBaseline(k)) && P.NMDoseBaseline(k) > 0 && dose_update('current', P, k);
end
have_rec = any(own);
if ~rep.one_location, rep.other_decider = rep.targets(~own); end
if rep.one_location
    rep.baselines = 'one location saved: doses not recomputed';
elseif W(1) < 1 || W(end) > numel(P.f)
    rep.baselines = 'the 2nd-harmonic window runs off the frequency axis';
elseif ~have_rec
    rep.baselines = ['no NMDoseBaseline for these firings (ScopeTool_Decider_Dose was not selected for them) and NMPREs is zeroed before ' ...
                     'every target: the doses cannot be recomputed exactly from this file'];
else
    rep.baselines = 'NMDoseBaseline (stored by ScopeTool_Decider_Dose)';
    if ~isempty(rep.other_decider)
        rep.baselines = sprintf('%s; targets %s were fired under another decider: no record or stored dose of their own', ...
                                rep.baselines, mat2str(rep.other_decider));
    end
    rep.dose = nan(1, numel(rep.targets));
    rep.stored_dose = nan(1, numel(rep.targets));
    for q = find(own)
        k = rep.targets(q);
        cols = find(round(ssn) == k);
        a = sum(P.NMs(W, cols), 1);
        a = a(isfinite(a) & a > 0);                      % the engine skips these bursts too
        rep.dose(q) = (5 + sum(a) / P.NMDoseBaseline(k)) / 1e4;
        if isfield(P, 'NMDose') && numel(P.NMDose) >= cols(end), rep.stored_dose(q) = P.NMDose(cols(end)); end
    end
    both = isfinite(rep.dose) & isfinite(rep.stored_dose);
    if any(both), rep.max_rel_diff = max(abs(rep.dose(both) - rep.stored_dose(both)) ./ rep.stored_dose(both)); end
end

% ---- verdict ---------------------------------------------------------------------------------------------------------
if ~rep.linear
    rep.verdict = 'NOT a linear amplitude spectrum: the dose is not defined on these spectra';
elseif ~isempty(rep.guard) || ~isempty(rep.acquisition)
    rep.verdict = 'linear amplitude spectra, but the acquisition differs from the training one: the models do not apply as they are';
elseif isfinite(rep.max_rel_diff) && rep.max_rel_diff > 1e-9
    rep.verdict = 'the stored doses differ from the ones recomputed from the file: report this';
else
    rep.verdict = 'spectra and settings as in training';
end
if ~opt.Quiet, print_(rep); end
end

function print_(rep)
fprintf('\n%s\n', rep.file);
sc = rep.scope; if isempty(sc), sc = '(not in the file)'; end
fprintf('  scope %s | %.4g MHz x %d samples | ffttype %g, fftaddwindow %g | carrier %.1f kHz | bins %.4f Hz\n', ...
        sc, rep.sample_rate / 1e6, rep.num_samples, rep.ffttype, rep.fftaddwindow, rep.f0_khz, rep.df_hz);
for k = 1:numel(rep.acquisition), fprintf('  ACQUISITION: %s\n', rep.acquisition{k}); end
fprintf('  spectra: %d negative, %d not finite values%s\n', rep.negative, rep.nonfinite, ...
        tern_(rep.linear, ' (a linear amplitude)', ' (NOT a linear amplitude)'));
if isempty(rep.guard), fprintf('  settings check: OK\n');
else, fprintf('  settings check: NOT VALIDATED - %s\n', strjoin(rep.guard, '; '));
end
if rep.one_location, fprintf('  one location saved\n');
else, fprintf('  targets %s, bursts %s\n', mat2str(rep.targets), mat2str(rep.bursts));
end
fprintf('  baselines: %s\n', rep.baselines);
if ~isempty(rep.dose)
    fprintf('  dose recomputed %s\n  dose stored     %s\n  max rel diff %.2g\n', mat2str(rep.dose, 4), mat2str(rep.stored_dose, 4), rep.max_rel_diff);
end
fprintf('  => %s\n\n', rep.verdict);
end

function v = tern_(c, a, b)
if c, v = a; else, v = b; end
end
