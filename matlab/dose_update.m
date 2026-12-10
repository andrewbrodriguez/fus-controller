function varargout = dose_update(action, varargin)
%DOSE_UPDATE  Online 2nd-harmonic dose for the NewScopeTool delivery readout. Read-only.
%
%   s = dose_update('new')                       fresh engine state
%   s = dose_update('step', s, P, big)           catch up on burst columns s.last_big+1 : big of P
%   [d, n, k] = dose_update('dose', s, ssn)      dose, bursts seen and bursts skipped for one target
%
%   P is NewScopeTool's `parameters` (or any struct with the same fields). NOTHING IN P IS MODIFIED.
%   Fields read: NMs, NMPREs, NMpresonication_N, f, f_0, Sub_Sonication_Index, Burst_Number.
%
%   Dose is what the delivery models were fit on (src/fus/online.py is the Python twin; the definition is
%   docs/newscopetool-integration/integration-spec.md section 2):
%       A_j  = sum of the LINEAR magnitude spectrum over the 41 bins centred on the bin nearest 2*f_0
%       B    = mean of A_j over the zero-volt baseline bursts
%       dose = (5 + sum over the target's bursts of A_j / B) / 1e4
%   There is no logarithm, no clipping and no time integral. NMCavH2 is a different number (dB of a mean
%   of logs, relative to a per-session baseline) and is not used.
%
%   NewScopeTool zeroes NMPREs before every target (init_current_sonication_data) and only the first
%   target acquires baseline bursts (getDummys), so B is captured once, while NMPREs holds them, and kept.
%   If NMPREs later holds a DIFFERENT usable baseline (a new run), everything is rebuilt. If `big` falls
%   below what was already processed (a target was run again, or a new run began), everything except B is
%   rebuilt from the columns up to `big`. NewScopeTool lays targets out in blocks of NBurstsForSonication
%   columns, so `big` can jump over unused columns: those have Sub_Sonication_Index = NaN and are skipped.
%   A call that skips bursts loses nothing: the loop catches up.
%
%   A burst whose window sum is NaN or not positive is skipped and counted. s.err explains why no dose can
%   be produced (empty when nothing is wrong). This function never throws on bad data.

switch lower(action)
    case 'new'
        varargout{1} = new_();
    case 'step'
        varargout{1} = step_(varargin{:});
    case 'dose'
        [varargout{1:3}] = dose_(varargin{:});
    otherwise
        error('dose_update:action', 'unknown action %s', action);
end
end

% ------------------------------------------------------------------------------------------------
function s = new_()
s = struct('half', 20, 'offset', 5, 'min_baseline', 3, 'scale', 1e4, ...
           'B', NaN, 'n_baseline', 0, 'f0_used', NaN, 'W', [], 'last_big', 0, 'err', '', ...
           'ssn_sum', zeros(1, 0), 'ssn_n', zeros(1, 0), 'ssn_skipped', zeros(1, 0), ...
           'ssn_last_burst', zeros(1, 0), 'dose_by_col', zeros(1, 0));
end

function tf = usable_(x)
tf = isscalar(x) && isfinite(x) && x > 0;
end

function s = reset_(s, keep_baseline)
if ~keep_baseline
    s.B = NaN;
    s.n_baseline = 0;
end
s.last_big = 0;
s.ssn_sum = zeros(1, 0);
s.ssn_n = zeros(1, 0);
s.ssn_skipped = zeros(1, 0);
s.ssn_last_burst = zeros(1, 0);
s.dose_by_col = zeros(1, 0);
end

function [ok, B, nb] = baseline_now_(s, P)
% The zero-volt bursts NMPREs holds right now, if usable.
ok = false; B = NaN; nb = 0;
if ~isfield(P, 'NMPREs') || isempty(P.NMPREs), return; end
n = 0;
if isfield(P, 'NMpresonication_N') && ~isempty(P.NMpresonication_N), n = P.NMpresonication_N; end
n = min(n, size(P.NMPREs, 2));
if n < s.min_baseline, return; end
areas = sum(P.NMPREs(s.W, 1:n), 1);
good = isfinite(areas) & areas > 0;
if nnz(good) < s.min_baseline, return; end
B = mean(areas(good));
nb = nnz(good);
ok = true;
end

function s = grow_(s, ssn)
n0 = numel(s.ssn_sum);
if ssn > n0
    s.ssn_sum(n0+1:ssn) = 0;
    s.ssn_n(n0+1:ssn) = 0;
    s.ssn_skipped(n0+1:ssn) = 0;
    s.ssn_last_burst(n0+1:ssn) = 0;
end
end

function s = step_(s, P, big)
f = P.f(:);
f0 = P.f_0;
if isempty(s.W) || f0 ~= s.f0_used
    [~, i0] = min(abs(f - 2 * f0));
    if i0 - s.half < 1 || i0 + s.half > numel(f)
        s.W = [];
        s.err = 'the 2nd-harmonic window runs off the frequency axis';
        return
    end
    s.W = (i0 - s.half):(i0 + s.half);
    s.f0_used = f0;
    s.err = '';
    s = reset_(s, false);                       % a different carrier invalidates everything
end
[ok, Bn, nb] = baseline_now_(s, P);
if ok && (~usable_(s.B) || abs(Bn - s.B) > 1e-9 * s.B)
    s = reset_(s, false);                       % first baseline, or a new run's baseline
    s.B = Bn;
    s.n_baseline = nb;
end
if ~usable_(s.B), return; end
big = min([big, size(P.NMs, 2), numel(P.Sub_Sonication_Index), numel(P.Burst_Number)]);
if big < s.last_big
    s = reset_(s, true);                        % a target was run again: rebuild from the columns
end
if numel(s.dose_by_col) < big
    s.dose_by_col(end+1:big) = NaN;
end
for j = s.last_big+1 : big
    ssn = P.Sub_Sonication_Index(j);
    if ~isfinite(ssn) || ssn < 1, continue; end
    ssn = round(ssn);
    s = grow_(s, ssn);
    bn = P.Burst_Number(j);
    if isfinite(bn)
        if bn <= s.ssn_last_burst(ssn)          % the same target again: start it over
            s.ssn_sum(ssn) = 0; s.ssn_n(ssn) = 0; s.ssn_skipped(ssn) = 0; s.ssn_last_burst(ssn) = 0;
        end
        s.ssn_last_burst(ssn) = bn;
    end
    a = sum(P.NMs(s.W, j));
    s.ssn_n(ssn) = s.ssn_n(ssn) + 1;
    if isfinite(a) && a > 0
        s.ssn_sum(ssn) = s.ssn_sum(ssn) + a;
    else
        s.ssn_skipped(ssn) = s.ssn_skipped(ssn) + 1;
    end
    s.dose_by_col(j) = (s.offset + s.ssn_sum(ssn) / s.B) / s.scale;
end
s.last_big = big;
end

function [d, n, k] = dose_(s, ssn)
d = NaN; n = 0; k = 0;
if ssn < 1 || ssn > numel(s.ssn_n), return; end
n = s.ssn_n(ssn);
k = s.ssn_skipped(ssn);
if n == 0 || ~usable_(s.B), d = NaN; return; end
d = (s.offset + s.ssn_sum(ssn) / s.B) / s.scale;
end
