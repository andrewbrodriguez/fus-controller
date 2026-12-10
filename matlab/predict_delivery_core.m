function out = predict_delivery_core(models, name, dose, dose_ref)
%PREDICT_DELIVERY_CORE  Look a dose up in the exported predictive-quantile table. Read-only, no sampling.
%
%   out = predict_delivery_core(models, 'M3a', dose)
%   out = predict_delivery_core(models, 'M3a', dose, dose_ref)     also the odds relative to a reference target
%
%   models  jsondecode(fileread('delivery_models.json'))  (written by scripts/export_delivery_models.py)
%   dose    one dose, or a vector of doses (the trajectory plot)
%
%   out.status   'ok' | 'below_range' | 'above_range' | 'no_dose'   (a cell array for a vector of doses)
%   out.q        n-by-5 fractions of GFP+ cells: q05 q25 q50 q75 q95 (NaN unless status is 'ok')
%   out.rel      [] or a struct (median, lo, hi): (dose / dose_ref) ^ beta1 at beta1's 50th, 5th, 95th percentile
%                (scalar dose and M3a only: the mouse offset cancels between two targets of one mouse)
%
%   Linear interpolation in log dose, the same as numpy.interp in fus.online (agreement ~1e-16). Python twin: DeliveryModels.predict.

if nargin < 4, dose_ref = NaN; end
if ~isfield(models.models, name)
    error('predict_delivery_core:model', 'unknown model %s', name);
end
n = numel(dose);
d = double(dose(:));
lo = models.dose.range(1);
hi = models.dose.range(2);
st = repmat({'no_dose'}, n, 1);
st(isfinite(d) & d > 0 & d < lo) = {'below_range'};
st(isfinite(d) & d > hi) = {'above_range'};
ok = isfinite(d) & d >= lo & d <= hi;
st(ok) = {'ok'};
q = nan(n, 5);
if any(ok)
    g = models.grid.log_dose(:);
    tab = models.models.(name).table;
    x = min(max(log(d(ok)), g(1)), g(end));       % log() may differ from numpy's in the last bit
    m = numel(g);
    i = min(max(sum(g(:)' <= x(:), 2), 1), m - 1); % interval of each dose. Plain arithmetic instead of interp1: this runs on every
    w = (x(:) - g(i)) ./ (g(i + 1) - g(i));        % burst, and interp1's function-file lookups stalled it for 10-30 ms now and then
    q(ok, :) = (1 - w) .* tab(i, :) + w .* tab(i + 1, :);
end
out = struct('model', name, 'dose', dose, 'status', [], 'q', q, 'rel', []);
if n == 1
    out.status = st{1};
else
    out.status = reshape(st, size(dose));
end
if n == 1 && ok(1) && strcmp(name, 'M3a') && isscalar(dose_ref) && isfinite(dose_ref) && dose_ref >= lo && dose_ref <= hi
    b = models.models.(name).slope_quantiles.values(:)';
    v = (dose / dose_ref) .^ b;
    out.rel = struct('median', v(2), 'lo', min(v(1), v(3)), 'hi', max(v(1), v(3)));
end
end
