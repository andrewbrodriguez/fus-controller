function F = bubble_update(P, big, mm)
%BUBBLE_UPDATE  BubbleBeat's live features for columns 1..big of a NewScopeTool session. Stateless and read-only.
%
%   F = bubble_update(parameters, big, models.models.BubbleBeat)
%
%   EXPLORATORY, POST HOC: a causal refit of final_model's BubbleBeat (final_model/live.py), so that each feature uses only
%   the targets fired so far. The prediction is predict_bubble_core(models, name, dose, F.shift(j), F.in_range(j)):
%       eta = beta0 + beta1*log(dose) + level + sync
%       level = gamma*(u3c - u_mean)       u3c: mean hh_rel of the targets so far, standardised. hh_rel of a target: mean
%                                          NMCavH2 from its first burst at or above the goal's lower edge, over the goal's
%                                          midpoint (NMgoalsSSN). The current target joins after min_level_bursts bursts
%                                          past that burst; before any target has one, level is 0.
%       sync  = theta7*dz7 + theta8*dz8    z7 = corr(NMCavH2, NMCavWB), z8 = cov (ddof 1) / var (ddof 0) over the target's
%                                          bursts, standardised; dz = z minus the mean of z over the targets so far that
%                                          have min_sync_bursts bursts, this one included (0 for the first). Before this
%                                          target has min_sync_bursts bursts with both levels finite, sync is 0.
%   Reads only Sub_Sonication_Index, NMCavH2, NMCavWB, NMgoalsSSN / NMHgoal, and for the settings check usebl, FreqRatios
%   and ReceiverFreq. Targets are taken in SSN order, each from its columns up to big. Everything is recomputed from those
%   columns on every call, so a Reset, a reopened window or a target fired again needs nothing special.
%
%   F (row vectors over columns 1..big):  level sync shift sync_on level_on u3c dz7 dz8 n_valid pos in_range
%     problems   cell of texts: why BubbleBeat's terms do not apply to this session ({} when nothing is found)
%     t_*        per SSN (index = SSN): t_last_col (0: no columns yet), t_hh_rel, t_n_after, t_z7, t_z8, t_n_valid,
%                t_level, t_sync, t_sync_on, t_level_on, t_in_range: the target's values at its last column so far
%   Python twin: fus.bubble.features (tests/test_bubble.py, matlab/check_bubblebeat.m).

EPS = 1e-12;
c = mm.coefficients; f = mm.features;
th = c.theta(:)';
nc = 0;
if isfield(P, 'Sub_Sonication_Index') && isnumeric(P.Sub_Sonication_Index)
    s = double(P.Sub_Sonication_Index(:)');
    nc = max(min(floor(double(big)), numel(s)), 0);
end
Hc = nan(1, nc); Wc = nan(1, nc);
if isfield(P, 'NMCavH2') && isnumeric(P.NMCavH2), H = double(P.NMCavH2(:)'); k = min(nc, numel(H)); Hc(1:k) = H(1:k); end
if isfield(P, 'NMCavWB') && isnumeric(P.NMCavWB), W = double(P.NMCavWB(:)'); k = min(nc, numel(W)); Wc(1:k) = W(1:k); end
F = struct('big', nc, 'level', zeros(1, nc), 'sync', zeros(1, nc), 'shift', zeros(1, nc), 'sync_on', false(1, nc), ...
           'level_on', false(1, nc), 'u3c', nan(1, nc), 'dz7', zeros(1, nc), 'dz8', zeros(1, nc), 'n_valid', zeros(1, nc), ...
           'pos', zeros(1, nc), 'in_range', true(1, nc), 'problems', {problems_(P, f.requires)}, ...
           't_last_col', zeros(1, 0), 't_hh_rel', nan(1, 0), 't_n_after', zeros(1, 0), 't_z7', nan(1, 0), 't_z8', nan(1, 0), ...
           't_n_valid', zeros(1, 0), 't_level', nan(1, 0), 't_sync', nan(1, 0), 't_sync_on', false(1, 0), ...
           't_level_on', false(1, 0), 't_in_range', false(1, 0));
if nc == 0, return; end
s = s(1:nc);
good = isfinite(s) & s >= 1;
rs = round(s);
ks = unique(rs(good));
if ~isempty(ks)
    K = max(ks);
    F.t_last_col = zeros(1, K); F.t_hh_rel = nan(1, K); F.t_n_after = zeros(1, K); F.t_z7 = nan(1, K); F.t_z8 = nan(1, K);
    F.t_n_valid = zeros(1, K); F.t_level = nan(1, K); F.t_sync = nan(1, K); F.t_sync_on = false(1, K);
    F.t_level_on = false(1, K); F.t_in_range = false(1, K);
end
rel_sum = 0; rel_n = 0; z7_sum = 0; z8_sum = 0; z_n = 0;
ru = f.range.u3c; r7 = f.range.dz7; r8 = f.range.dz8;
for k = ks(:)'
    cols = find(good & rs == k);
    m = numel(cols);
    h = Hc(cols); w = Wc(cols);
    fh = find(isfinite(h));
    relc = nan(1, m); cntc = zeros(1, m);
    g = goal_(P, k);
    if ~isempty(g) && ~isempty(fh)
        [r, cn] = hh_rel_(h(fh), g(1), g(2));
        relc = ffill_(r, fh, m, NaN);
        cntc = ffill_(cn, fh, m, 0);
    end
    fv = find(isfinite(h) & isfinite(w));
    nv = ffill_(1:numel(fv), fv, m, 0);
    z7c = zeros(1, m); z8c = zeros(1, m);
    if ~isempty(fv)
        [a7, a8] = sync_(h(fv), w(fv), EPS);
        z7c = (ffill_(a7, fv, m, 0) - f.mu_z7) / max(f.sd_z7, EPS);
        z8c = (ffill_(a8, fv, m, 0) - f.mu_z8) / max(f.sd_z8, EPS);
    end
    own = isfinite(relc) & cntc >= f.min_level_bursts;
    ro = relc; ro(~own) = 0;
    num = rel_sum + ro;
    den = rel_n + double(own);
    has = den > 0;
    u3 = nan(1, m);
    u3(has) = (num(has) ./ den(has) - f.mu_u) / f.sd_u;
    level = zeros(1, m);
    level(has) = c.gamma * (u3(has) - c.u_mean);
    on = nv >= f.min_sync_bursts;
    d7 = zeros(1, m); d8 = zeros(1, m);
    d7(on) = z7c(on) - (z7_sum + z7c(on)) / (z_n + 1);
    d8(on) = z8c(on) - (z8_sum + z8c(on)) / (z_n + 1);
    sync = zeros(1, m);
    sync(on) = th(1) * d7(on) + th(2) * d8(on);
    inr = true(1, m);
    inr(has) = inr(has) & u3(has) >= ru(1) & u3(has) <= ru(2);
    inr(on) = inr(on) & d7(on) >= r7(1) & d7(on) <= r7(2) & d8(on) >= r8(1) & d8(on) <= r8(2);
    F.level(cols) = level; F.sync(cols) = sync; F.shift(cols) = level + sync;
    F.sync_on(cols) = on; F.level_on(cols) = has; F.u3c(cols) = u3;
    F.dz7(cols) = d7; F.dz8(cols) = d8; F.n_valid(cols) = nv; F.pos(cols) = 1:m; F.in_range(cols) = inr;
    F.t_last_col(k) = cols(end); F.t_hh_rel(k) = relc(end); F.t_n_after(k) = cntc(end); F.t_z7(k) = z7c(end);
    F.t_z8(k) = z8c(end); F.t_n_valid(k) = nv(end); F.t_level(k) = level(end); F.t_sync(k) = sync(end);
    F.t_sync_on(k) = on(end); F.t_level_on(k) = has(end); F.t_in_range(k) = inr(end);
    if own(end), rel_sum = rel_sum + relc(end); rel_n = rel_n + 1; end
    if on(end), z7_sum = z7_sum + z7c(end); z8_sum = z8_sum + z8c(end); z_n = z_n + 1; end
end
end

% ================================================================================================
function [z7, z8] = sync_(h, w, EPS)
% running corr and cov/var over the bursts so far; shifted by the first burst (the features do not depend on a shift)
x = h - h(1); y = w - w(1);
n = 1:numel(h);
sx = cumsum(x); sy = cumsum(y);
cxx = cumsum(x .* x) - sx .* sx ./ n;
cyy = cumsum(y .* y) - sy .* sy ./ n;
cxy = cumsum(x .* y) - sx .* sy ./ n;
cxx = max(cxx, 0); cyy = max(cyy, 0);
ok = n > 2 & sqrt(cxx ./ n) > EPS & sqrt(cyy ./ n) > EPS;
z7 = zeros(size(n)); z8 = zeros(size(n));
z7(ok) = cxy(ok) ./ sqrt(cxx(ok) .* cyy(ok));
z8(ok) = (cxy(ok) ./ (n(ok) - 1)) ./ (cxx(ok) ./ n(ok) + EPS);
end

function [rel, cnt] = hh_rel_(h, lo, hi)
m = numel(h);
rel = nan(1, m); cnt = zeros(1, m);
g = 0.5 * (lo + hi);
r = find(h >= lo, 1);
if isempty(r) || ~isfinite(g) || g == 0, return; end
k = 1:(m - r + 1);
rel(r:end) = cumsum(h(r:end)) ./ k / g;
cnt(r:end) = k;
end

function out = ffill_(v, at, m, fill)
% each of m positions holds the latest value given at or before it (positions `at`, ascending); `fill` before the first
out = fill * ones(1, m);
if isempty(at), return; end
ind = zeros(1, m); ind(at) = 1;
idx = cumsum(ind);
has = idx > 0;
out(has) = v(idx(has));
end

function g = goal_(P, k)
g = [];
names = {'NMgoalsSSN', 'NMHgoal'};
for q = 1:2
    nm = names{q};
    if ~isfield(P, nm) || ~isnumeric(P.(nm)) || isempty(P.(nm)), continue; end
    a = double(P.(nm));
    if size(a, 2) ~= 2 && size(a, 1) == 2 && size(a, 2) == 1, a = a'; end
    if size(a, 2) ~= 2, continue; end
    if size(a, 1) >= k
        row = a(k, :);
    elseif size(a, 1) == 1
        row = a(1, :);
    else
        continue
    end
    if all(isfinite(row)) && row(2) >= row(1), g = row; return; end
end
end

function probs = problems_(P, q)
probs = {};
if ~isfield(P, 'NMCavH2') || ~isfield(P, 'NMCavWB')
    probs{end+1} = 'no NMCavH2 / NMCavWB in parameters (BubbleBeat reads the lab decider''s harmonic and wideband levels)';
end
if isfield(P, 'usebl') && (isnumeric(P.usebl) || islogical(P.usebl)) && ~isempty(P.usebl) && double(P.usebl(1)) ~= 0
    probs{end+1} = 'usebl is on: the harmonic level has a voltage baseline taken off, which training did not have';
end
if isfield(P, 'FreqRatios') && isnumeric(P.FreqRatios)
    a = double(P.FreqRatios(:)'); fr = double(q.freq_ratios(:)');
    if numel(a) < 2 || ~all(abs(a(1:2) - fr) <= 1e-8 + 1e-5 * abs(fr))
        probs{end+1} = sprintf('FreqRatios(1:2) = [%s], not [%s] (the harmonic level BubbleBeat was fit on)', ...
            strjoin(arrayfun(@(v) sprintf('%g', v), a(1:min(2, end)), 'UniformOutput', false), ' '), ...
            strjoin(arrayfun(@(v) sprintf('%g', v), fr, 'UniformOutput', false), ' '));
    end
end
if isfield(P, 'ReceiverFreq') && isnumeric(P.ReceiverFreq) && ~isempty(P.ReceiverFreq)
    x = double(P.ReceiverFreq(1));
    if ~(abs(x - q.receiver_hz) <= q.receiver_rel_tol * q.receiver_hz)
        probs{end+1} = sprintf('wideband band at ReceiverFreq %.2f MHz, not %.2f MHz', x / 1e6, q.receiver_hz / 1e6);
    end
end
end
