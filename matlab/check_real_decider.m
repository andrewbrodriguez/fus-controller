function out = check_real_decider(varargin)
%CHECK_REAL_DECIDER  Run the lab's own ScopeTool_Decider.m, with and without ScopeTool_Decider_Dose around it, on synthetic spectra.
%
%   out = check_real_decider
%
%   Needs the lab's NewScopeTool folder next to the project (git-ignored; skipped with out.ran = false when it is missing). Uses the
%   controller's own band definitions (ScopeToolController('get_frequency_bands')) and a copy of the baseline arithmetic of its
%   getDummys, with spectra made up here: a noise floor, a 2nd-harmonic bump that follows the commanded voltage, and one wideband
%   burst. Two runs with the same random draws, plain decider and wrapped decider, must give the same voltage on every burst and the
%   same value in every `parameters` field except our own NMDose* ones; the stored dose must equal the dose computed here directly
%   from the spectra. The real decider needs nanmean/nansum (Statistics Toolbox): when they are missing, the harness-only shims
%   in harness_only/shims are put on the path for the duration of the call.
%
%   NOT a test of the physics (the spectra are invented) and NOT the lab's controller: only the lab's decider function and band code run.

here = fileparts(mfilename('fullpath'));
lab = fullfile(here, '..', 'NewScopeTool');
out = struct('ran', false, 'reason', '', 'bursts', 0, 'voltage_equal', false, 'fields_equal', false, 'differing', {{}}, ...
             'dose_rel_err', NaN, 'n_events', 0, 'shims', false);
if ~isfile(fullfile(lab, 'ScopeTool_Decider.m')) || ~isfile(fullfile(lab, 'ScopeToolController.m'))
    out.reason = 'the lab''s NewScopeTool folder is not next to the project';
    return
end
p0 = path;
cleaner = onCleanup(@() path(p0));
addpath(lab);
addpath(fullfile(here, 'harness_only'));
if isempty(which('nanmean')) || isempty(which('nansum'))
    addpath(fullfile(here, 'harness_only', 'shims'));
    out.shims = true;
end

global parameters graphics niscope AWG posx handles timers %#ok<NUSED>
nT = 2; NB = 40; ndummy = 10; F = 837e3;
fs = 10e6; N = 2^19; df = fs / N;                          % 19.0735 Hz bins, as the saved mouse sessions
niscope = struct('SampleRate', fs, 'DecimateN', 1, 'timeaxis', (0:N-1) / fs, 'freqaxis', (0:N/2-1) * df);
AWG = struct('TWOAWG', 0, 'Frequency', F);
fig = figure('Visible', 'off', 'HandleVisibility', 'off');
fcleaner = onCleanup(@() delete(fig(isvalid(fig))));
ax = axes('Parent', fig);

res = struct();
for variant = {'plain', 'dose'}
    v = variant{1};
    rng(7);
    parameters = struct('f_0', F, 'MinFreqToSave', 0.9 * F, 'MaxFreqToSave', 3.6 * F, 'W1', 900, 'W2', 10000, 'W3', 2500, ...
        'ReceiverFreq', 0.66e6, 'FreqRatios', [2 3 2.5 1.5], 'NumberOfSubSonications', nT, 'NBurstsForSonication', NB, ...
        'DummyBursts', ndummy, 'MinBurstsForControl', 5, 'MaxBurstsForControl', 30, 'MINVoltage', 0.01, 'MAXVoltage', 0.14, ...
        'MINVoltageVal', 0.01, 'MAXVoltageVal', 0.14, 'ramp', 0, 'rampstep', 0.01, 'usebl', 0, 'NMHgoal', [10 12], ...
        'NMPgain', 222, 'NMPgain2', 30, 'NMReduceVoltageRatio', 0.75, 'MAXWBevents', 2, 'ignoreSUW', [1 0 0], ...
        'SUBHTHfactor', 12, 'UHTHfactor', 12, 'WBTHfactor', 12, 'ControlButtonEnabled', 1, 'interleave_low', 0);
    ScopeToolController('get_frequency_bands');            % the lab's own band definitions: parameters.f, FreqShowij, NMbandH2 ...
    nb = numel(parameters.f);
    ncol = NB * nT;
    parameters.NMs = zeros(nb, ncol); parameters.NMPREs = zeros(nb, ndummy);
    parameters.Burst_Number = nan(1, ncol); parameters.Sub_Sonication_Index = nan(1, ncol); parameters.T_in_Sonication = nan(1, ncol);
    parameters.NMCavH2 = nan(1, ncol); parameters.NMCavSUBH = nan(1, ncol); parameters.NMCavUH = nan(1, ncol);
    parameters.NMCavWB = nan(1, ncol); parameters.NMCavNZ = nan(1, ncol); parameters.flagtrack = nan(1, ncol);
    parameters.NextSSNVoltage = 0.01 * ones(1, nT); parameters.MaxSSNVoltage = 0.14 * ones(1, nT);
    parameters.NMgoalsSSN = repmat(parameters.NMHgoal, nT, 1); parameters.NUMWBevents = zeros(1, nT); parameters.NGoodSSN = zeros(1, nT);
    parameters.NMVoltageAverage = []; parameters.NUMWB = 0; parameters.status = 0; parameters.bigindex = 0; parameters.index = 0;
    parameters.NMpresonication_S = 0; parameters.NMpresonication_N = 0;
    for k = 1:nT
        parameters.NextVoltageAverage(k).d = [];
        graphics.HINZ(k) = animatedline(ax); graphics.HIUH(k) = animatedline(ax);
        graphics.HISUBH(k) = animatedline(ax); graphics.HIWB(k) = animatedline(ax);
    end
    graphics.ylim2 = [-12 24];
    parameters.CONTROLLERNAME = 'ScopeTool_Decider';
    if strcmp(v, 'dose')
        parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';
        parameters.NMDosePrintEvery = 0;
        clear ScopeTool_Decider_Dose
        ScopeTool_Decider_Dose;                                 % the warm-up call a Controller Script makes before SONICATE
    end
    % the dummy bursts and what getDummys derives from them (ScopeToolController.m lines 676-773)
    n0 = 1e-4;
    for c = 1:ndummy
        s = noise_(nb, n0);
        parameters.NMPREs(:, c) = s;
        S = 20 * log10(s); S(isinf(S)) = 0; S(isnan(S)) = 0;
        parameters.NMpresonication_S = parameters.NMpresonication_S + S;
        parameters.NMpresonication_N = parameters.NMpresonication_N + 1;
    end
    goodij = ones(size(parameters.f));
    for r = 0.5:0.5:10, goodij(parameters.f >= r * F - 2500 & parameters.f <= r * F + 2500) = 0; end
    dd = parameters.NMPREs(goodij == 1, :);
    parameters.goodij = goodij;
    parameters.fdivider = 10 .^ mean(log10(dd(:)));
    bl = log10(parameters.fdivider);
    corr_ = @(band) 20 * mean(sum(log10(parameters.NMPREs(band, :)), 1) / length(band) - bl);
    parameters.Hcorrection = corr_([parameters.NMbandH2 parameters.NMbandH3]);
    parameters.UHcorrection = corr_(parameters.NMbandUH);
    parameters.SUBHcorrection = corr_(parameters.NMbandSUBH);
    parameters.WBcorrection = corr_(parameters.NMbandWB);
    for nm = {'SUBH', 'UH', 'WB'}
        foo = parameters.NMpresonication_S(parameters.(['NMband' nm{1}])) / parameters.NMpresonication_N;
        parameters.(['NM' nm{1} 'thrsh']) = parameters.([nm{1} 'THfactor']) * std(foo(:));
        parameters.(['cur' nm{1} '000']) = mean(foo(:));
    end
    % the targets, in the order and with the per-burst bookkeeping of ScopeToolController('sonication_data')
    volts = nan(nT, NB); events = 0;
    for tk = 1:nT
        blk = (tk - 1) * NB + (1:NB);
        parameters.NMs(:, blk) = 0; parameters.Burst_Number(blk) = nan; parameters.Sub_Sonication_Index(blk) = nan;
        if tk > 1, parameters.NMPREs = zeros(nb, ndummy); end          % init_current_sonication_data zeroes it; only target 1 re-fills it
        parameters.bigindex = (tk - 1) * NB; parameters.index = 0; parameters.current_SSN = tk;
        parameters.NextSSNVoltage(tk) = parameters.MINVoltageVal;
        for ti = 1:NB
            parameters.index = ti; parameters.bigindex = parameters.bigindex + 1; big = parameters.bigindex;
            parameters.curVoltage = round(10000 * parameters.NextSSNVoltage(tk)) / 10000;
            parameters.MAXVoltage = parameters.MaxSSNVoltage(tk);
            parameters.NMVoltageAverage = parameters.NextVoltageAverage(tk).d;
            parameters.NMHgoal = parameters.NMgoalsSSN(tk, :);
            parameters.NUMWB = parameters.NUMWBevents(tk);
            if ti < parameters.MinBurstsForControl, parameters.status = 0;
            elseif ti < parameters.MaxBurstsForControl, parameters.status = 1;
            elseif ti < NB, parameters.status = 3; else, parameters.status = 4; end
            rng(1000 * tk + ti);                                           % the same draws whichever decider runs
            hdb = 11 + 15 * log10(max(parameters.curVoltage, 1e-6) / 0.03);   % H2 level in dB over the floor follows the voltage
            s = noise_(nb, n0);
            s(parameters.NMbandH2) = s(parameters.NMbandH2) * 10 ^ (hdb / 20);
            if tk == 2 && ti == 20, s(parameters.NMbandWB) = s(parameters.NMbandWB) * 400; end   % a wideband burst
            parameters.NMs(:, big) = s;
            parameters.T_in_Sonication(big) = ti; parameters.Burst_Number(big) = ti; parameters.Sub_Sonication_Index(big) = tk;
            nv = feval(parameters.CONTROLLERNAME, parameters.bigindex, parameters.index);
            if nv < 0, nv = 0; end
            if nv > parameters.MAXVoltage, nv = parameters.MAXVoltage; end
            parameters.NextSSNVoltage(tk) = nv; parameters.MaxSSNVoltage(tk) = parameters.MAXVoltage;
            parameters.NextVoltageAverage(tk).d = parameters.NMVoltageAverage; parameters.NUMWBevents(tk) = parameters.NUMWB;
            volts(tk, ti) = nv;
        end
        events = events + parameters.NUMWBevents(tk);
    end
    res.(v) = struct('volts', volts, 'p', rmfield_(parameters, {'NMs'}), 'events', events, 'NMs', parameters.NMs);
    W = dose_window_(parameters.f, F);
end
out.ran = true;
out.bursts = nT * NB;
out.n_events = res.dose.events;
out.voltage_equal = isequaln(res.plain.volts, res.dose.volts);
pa = res.plain.p; pb = res.dose.p;
fa = fieldnames(pa); fb = fieldnames(pb);
extra = setdiff(fb, fa);
diffs = {};
for k = 1:numel(fa)
    if any(strcmp(fa{k}, fb)) && ~strcmp(fa{k}, 'CONTROLLERNAME') && ~isequaln(pa.(fa{k}), pb.(fa{k})), diffs{end+1} = fa{k}; end %#ok<AGROW>
end
out.differing = diffs;
out.new_fields = extra(:)';
out.fields_equal = isempty(diffs) && isempty(setdiff(fa, fb)) && all(startsWith(extra, 'NMDose') | strcmp(extra, 'NMDeliveryQ'));
% the dose, directly from the spectra: (5 + sum of window sums / baseline) / 1e4; the baseline is target 1's dummy bursts (same draws)
rng(7);
base = zeros(numel(res.dose.NMs(:, 1)), ndummy);
for c = 1:ndummy, base(:, c) = noise_(size(base, 1), n0); end
B = mean(sum(base(W, :), 1));
err = 0;
for tk = 1:nT
    blk = (tk - 1) * NB + (1:NB);
    A = sum(res.dose.NMs(W, blk), 1);
    expect = (5 + cumsum(A) / B) / 1e4;
    err = max(err, max(abs(pb.NMDose(blk) - expect) ./ expect));
end
out.dose_rel_err = err;
out.dose_final = pb.NMDose(NB * (1:nT));
out.voltage_range = [min(res.dose.volts(:)) max(res.dose.volts(:))];
out.flagtrack_values = unique(pb.flagtrack(isfinite(pb.flagtrack)));
end

% ------------------------------------------------------------------------------------------------
function s = noise_(n, n0)
s = n0 * exp(0.1 * randn(n, 1));
end

function p = rmfield_(p, names)
for k = 1:numel(names), if isfield(p, names{k}), p = rmfield(p, names{k}); end, end
end

function W = dose_window_(f, F)
[~, i0] = min(abs(f(:) - 2 * F));
W = (i0 - 20):(i0 + 20);
end
