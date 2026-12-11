function out = predict_bubble_core(models, name, dose, shift, in_range)
%PREDICT_BUBBLE_CORE  BubbleBeat's prediction: look eta up in the exported predictive-quantile table. Read-only, no sampling.
%
%   out = predict_bubble_core(models, 'BubbleBeat', dose, shift, in_range)
%
%   dose      one dose or a vector (the trajectory plot); shift, in_range: bubble_update's F.shift and F.in_range for the
%             same columns (scalars are expanded)
%   eta = beta0 + beta1*log(dose) + shift, looked up in the model's eta_grid (linear interpolation, as numpy.interp).
%
%   out.status   'ok' | 'below_range' | 'above_range' | 'no_dose' | 'out_of_range' (a cell array for a vector of doses).
%                The dose range is the model's own (its 47 training targets); 'out_of_range': a harmonic/wideband feature,
%                or eta, outside what the model was fit on.
%   out.q        n-by-5 fractions of GFP+ cells: q05 q25 q50 q75 q95 (NaN unless status is 'ok')
%   out.eta      n-by-1 linear predictor (NaN without a dose)
%   Python twin: fus.online.DeliveryModels.predict with shift and in_range.

mm = models.models.(name);
n = numel(dose);
d = double(dose(:));
sh = double(shift(:)); if isscalar(sh), sh = repmat(sh, n, 1); end
ir = logical(in_range(:)); if isscalar(ir), ir = repmat(ir, n, 1); end
lo = mm.dose_range(1); hi = mm.dose_range(2);
st = repmat({'no_dose'}, n, 1);
st(isfinite(d) & d > 0 & d < lo) = {'below_range'};
st(isfinite(d) & d > hi) = {'above_range'};
okd = isfinite(d) & d >= lo & d <= hi;
eta = nan(n, 1);
eta(okd) = mm.coefficients.beta0 + mm.coefficients.beta1 * log(d(okd)) + sh(okd);
g = mm.eta_grid(:);
ok = okd & ir & isfinite(eta) & eta >= g(1) & eta <= g(end);
st(okd & ~ok) = {'out_of_range'};
st(ok) = {'ok'};
q = nan(n, 5);
if any(ok)
    tab = mm.table;
    x = eta(ok);
    m = numel(g);
    i = min(max(sum(g(:)' <= x(:), 2), 1), m - 1);   % plain arithmetic, as predict_delivery_core (no interp1 in the burst loop)
    w = (x(:) - g(i)) ./ (g(i + 1) - g(i));
    q(ok, :) = (1 - w) .* tab(i, :) + w .* tab(i + 1, :);
end
out = struct('model', name, 'dose', dose, 'status', [], 'q', q, 'rel', [], 'eta', eta);
if n == 1
    out.status = st{1};
else
    out.status = reshape(st, size(dose));
end
end
