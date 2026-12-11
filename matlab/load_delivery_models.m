function [m, msg, sha] = load_delivery_models(file)
%LOAD_DELIVERY_MODELS  Read and validate delivery_models.json (default: the one next to this file).
%
%   [m, msg, sha] = load_delivery_models                 m: the decoded file; sha: its SHA-256 (lower-case hex)
%   [m, msg, sha] = load_delivery_models('other.json')
%
%   Validated at load, so that a bad, truncated or old file disables the readout instead of showing numbers: m = [] and
%   msg says why. A model is a table over the file's log-dose grid (kind 'dose': M3a, M2) or over its own grid of the
%   linear predictor (kind 'eta': BubbleBeat, with its coefficients and feature constants). Used by DeliveryPredictorTool.m and ScopeTool_Decider_Dose.m. No globals, nothing written.
%   jsondecode needs MATLAB R2016b or later, the newest function the readout's files use; on an older MATLAB the readout
%   switches itself off and says so. The SHA-256 uses MATLAB's Java and reads 'unavailable' without it.

if nargin < 1 || isempty(file)
    file = fullfile(fileparts(mfilename('fullpath')), 'delivery_models.json');
end
msg = ''; sha = 'unavailable';
if exist('jsondecode') == 0 %#ok<EXIST>                 any kind: built-in, file or P-code
    m = []; msg = sprintf('this MATLAB (%s) has no jsondecode: the readout needs R2016b or later', version);
    return
end
try
    m = jsondecode(fileread(file));
    if ~isfield(m, 'schema') || m.schema ~= 1, error('unsupported schema'); end
    for f = {'requires', 'dose', 'grid', 'models', 'limits', 'quantile_levels'}
        if ~isfield(m, f{1}), error('missing field %s', f{1}); end
    end
    g = m.grid.log_dose(:);
    if numel(g) < 2 || any(~isfinite(g)) || any(diff(g) <= 0), error('bad grid'); end
    lo = m.dose.range(1); hi = m.dose.range(2);
    if ~(lo > 0 && hi > lo) || abs(log(lo) - g(1)) > 1e-9 || abs(log(hi) - g(end)) > 1e-9
        error('dose range does not match the grid');
    end
    names = fieldnames(m.models);
    if isempty(names), error('no models'); end
    for k = 1:numel(names)
        mm = m.models.(names{k});
        kind = 'dose';
        if isfield(mm, 'kind'), kind = mm.kind; end
        switch kind
            case 'dose'                                     % a table over the file's log-dose grid
                ax = g;
            case 'eta'                                      % BubbleBeat: a table over its own grid of the linear predictor
                ax = mm.eta_grid(:);
                if numel(ax) < 2 || any(~isfinite(ax)) || any(diff(ax) <= 0), error('model %s: bad eta grid', names{k}); end
                eta_ok_(mm, names{k});
            otherwise
                error('model %s: unknown kind %s', names{k}, kind);
        end
        t = mm.table;
        if ~isequal(size(t), [numel(ax) 5]) || any(~isfinite(t(:))) || any(t(:) < 0) || any(t(:) > 1)
            error('model %s: bad table', names{k});
        end
        if any(any(diff(t, 1, 2) < 0)), error('model %s: quantiles cross', names{k}); end
        if ~isfield(mm, 'badge') || ~isfield(mm, 'title') || ~(isfield(mm, 'test_mice_7_8') || isfield(mm, 'record'))
            error('model %s: metadata', names{k});
        end
    end
    if ~isfield(m.models, 'M3a') || numel(m.models.M3a.slope_quantiles.values) ~= 3, error('M3a slope quantiles'); end
catch ME
    m = []; msg = ME.message;
end
if ~isempty(m), sha = sha256_(file); end
end

function eta_ok_(mm, name)
% what bubble_update and predict_bubble_core read from a BubbleBeat entry: present, finite, and the right shape
c = mm.coefficients; f = mm.features;
v = [c.beta0, c.beta1, c.gamma, c.u_mean, f.mu_u, f.sd_u, f.mu_z7, f.sd_z7, f.mu_z8, f.sd_z8];
if numel(c.theta) ~= 2 || any(~isfinite([v, c.theta(:)'])) || any([f.sd_u, f.sd_z7, f.sd_z8] <= 0)
    error('model %s: bad coefficients', name);
end
dr = mm.dose_range;
if numel(dr) ~= 2 || ~(dr(1) > 0 && dr(2) > dr(1)), error('model %s: bad dose range', name); end
r = f.range;
for q = {'u3c', 'dz7', 'dz8'}
    x = r.(q{1});
    if numel(x) ~= 2 || any(isnan(x)) || x(2) < x(1), error('model %s: bad feature range %s', name, q{1}); end
end
if ~(f.min_sync_bursts >= 3 && f.min_level_bursts >= 1), error('model %s: bad burst counts', name); end
rq = f.requires;
if numel(rq.freq_ratios) ~= 2 || ~(rq.receiver_hz > 0 && rq.receiver_rel_tol > 0), error('model %s: bad requirements', name); end
end

function h = sha256_(file)
h = 'unavailable';
try
    md = java.security.MessageDigest.getInstance('SHA-256');
    fid = fopen(file, 'r');
    b = fread(fid, inf, '*uint8');
    fclose(fid);
    md.update(b);
    d = typecast(md.digest(), 'uint8');
    h = lower(reshape(dec2hex(d, 2)', 1, []));
catch
end
end
