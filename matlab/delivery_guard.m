function probs = delivery_guard(models, P, eng, ssn, scope)
%DELIVERY_GUARD  Why the delivery models do not apply to this session: a cell array of texts, {} when nothing is wrong.
%
%   probs = delivery_guard(models, parameters, eng)
%   probs = delivery_guard(models, parameters, eng, ssn, niscope)
%
%   models: from load_delivery_models; parameters: the controller's struct (only f, f_0, NMDoseF0 and interleave_low are
%   read; the carrier checked is the one the dose window is centred on, dose_update('f0', P));
%   eng: the dose_update state (n_baseline, err). ssn (optional): judge the zero-volt bursts behind THAT target's baseline
%   (each target keeps the baseline current when it started, dose_update.m). niscope (optional, the controller's struct):
%   its ffttype must be 2, a linear amplitude spectrum (ScopeToolDefaults.m; 1 is dB, 3 phase). The models were fit at an
%   837 kHz carrier with 19.07 Hz bins, linear amplitude spectra, a baseline of zero-volt bursts and no interleaved
%   low-voltage bursts; outside that they say nothing. Pure function: no globals. Python twin: fus.online.check_settings.

probs = {};
r = models.requires;
if ~isfield(P, 'f') || numel(P.f) < 2 || ~isfield(P, 'f_0')
    probs{end+1} = 'no frequency axis or carrier';
    return
end
f0 = dose_update('f0', P);
df = P.f(2) - P.f(1);
if ~(abs(f0 - r.f0_hz) <= r.f0_rel_tol * r.f0_hz)
    probs{end+1} = sprintf('carrier %.1f kHz is not %.0f kHz (+/-%.0f%%)', f0 / 1e3, r.f0_hz / 1e3, 100 * r.f0_rel_tol);
end
if ~(abs(df - r.df_hz) <= r.df_rel_tol * r.df_hz)
    probs{end+1} = sprintf('bin width %.2f Hz is not %.2f Hz (+/-%.0f%%)', df, r.df_hz, 100 * r.df_rel_tol);
end
nb = eng.n_baseline;
if nargin >= 4 && isscalar(ssn) && isfinite(ssn) && ssn == round(ssn) && isfield(eng, 'ssn_nb') && ssn >= 1 && ...
        ssn <= numel(eng.ssn_nb) && eng.ssn_nb(ssn) > 0
    nb = eng.ssn_nb(ssn);
end
if nb < r.min_baseline_bursts
    probs{end+1} = sprintf('only %d zero-volt baseline bursts (need %d)', nb, r.min_baseline_bursts);
end
if nargin >= 5 && isstruct(scope) && isfield(scope, 'ffttype') && isnumeric(scope.ffttype) && isscalar(scope.ffttype) && scope.ffttype ~= 2
    probs{end+1} = sprintf('spectra are not linear amplitude (niscope.ffttype %g; 2 is linear, 1 dB)', scope.ffttype);
end
ilow = 0;
if isfield(P, 'interleave_low') && ~isempty(P.interleave_low), ilow = P.interleave_low; end
if ilow ~= r.interleave_low, probs{end+1} = 'interleaved low-voltage bursts are on'; end
if ~isempty(eng.err), probs{end+1} = eng.err; end
end
