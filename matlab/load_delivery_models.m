function [m, msg, sha] = load_delivery_models(file)
%LOAD_DELIVERY_MODELS  Read and validate delivery_models.json (default: the one next to this file).
%
%   [m, msg, sha] = load_delivery_models                 m: the decoded file; sha: its SHA-256 (lower-case hex)
%   [m, msg, sha] = load_delivery_models('other.json')
%
%   Validated at load, so that a bad, truncated, old or foreign file disables the readout instead of showing numbers: m = []
%   and msg says why. This is the one judge on the lab's computer: a file written by scripts/export_delivery_models.py or
%   scripts/fit_delivery_model.py is held to the same rules in Python first (src/fus/modelfile.py, layout in
%   docs/newscopetool-integration/model-file.md), so to check a file you are about to drop in, call this on it:
%       [m, msg] = load_delivery_models('C:\path\new_models.json')
%   A model is a table over the file's log-dose grid (kind 'dose': M3a, M2) or over its own grid of the linear predictor
%   (kind 'eta': BubbleBeat, with its coefficients and feature constants). An 'eta' model declares the feature set it was fit
%   on (feature_set) and is refused unless matlab/bubble_update.m implements that set: the file holds numbers, not code, so a
%   retrained file must keep the feature definition. Which models the file holds is up to it (none is required by name).
%   Used by DeliveryPredictorTool.m, ScopeTool_Decider_Dose.m and check_session_file.m. No globals, nothing written.
%   jsondecode needs MATLAB R2016b or later, the newest function the readout's files use; on an older MATLAB the readout
%   switches itself off and says so. The SHA-256 uses MATLAB's Java and reads 'unavailable' without it.

SCHEMA = 2;
FEATURE_SETS = {'bubblebeat_v1'};                           % the feature definitions bubble_update.m implements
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
    p = file_problems_(m, SCHEMA, FEATURE_SETS);
    if ~isempty(p), error('%s', strjoin(p(1:min(3, end)), '; ')); end
catch ME
    m = []; msg = ME.message;
end
if ~isempty(m), sha = sha256_(file); end
end

% ================================================================================================
function p = file_problems_(m, SCHEMA, FEATURE_SETS)
% what is wrong with the decoded file, as a cell array of texts ({} when the readout may use it). The Python twin is
% fus.modelfile.validate: keep the two in step (tests/test_modelfile.py gives both the same broken files).
p = {};
if ~isstruct(m) || ~isscalar(m), p = {'the file is not a JSON object'}; return; end
if ~isfield(m, 'schema') || ~num_(m.schema) || m.schema ~= SCHEMA
    p = {sprintf('unsupported schema: this loader reads schema %d', SCHEMA)}; return
end
for f = {'requires', 'dose', 'grid', 'models', 'limits', 'quantile_levels'}
    if ~isfield(m, f{1}), p{end+1} = sprintf('missing field %s', f{1}); end %#ok<AGROW>
end
if ~isempty(p), return; end
if ~isfield(m, 'created') || ~text_(m.created), p{end+1} = 'created: missing'; end
q = m.quantile_levels;
if ~isnumeric(q) || numel(q) ~= 5 || any(~isfinite(q(:))) || any(abs(q(:)' - [0.05 0.25 0.5 0.75 0.95]) > 1e-9)
    p{end+1} = 'quantile_levels must be [0.05 0.25 0.5 0.75 0.95]';
end
rq = {'f0_hz', 'f0_rel_tol', 'df_hz', 'df_rel_tol', 'min_baseline_bursts', 'interleave_low'};
r = m.requires;
if ~isstruct(r) || ~all(cellfun(@(k) isfield(r, k) && num_(r.(k)), rq))
    p{end+1} = ['requires: needs the numbers ' strjoin(rq, ', ')];
elseif ~(r.f0_hz > 0 && r.df_hz > 0 && r.f0_rel_tol > 0 && r.df_rel_tol > 0 && r.min_baseline_bursts >= 1)
    p{end+1} = 'requires: carrier, bin width and tolerances must be positive';
end
if ~texts_(m.limits), p{end+1} = 'limits: needs a list of texts'; end
if ~isstruct(m.grid) || ~isfield(m.grid, 'log_dose') || ~vec_(m.grid.log_dose, 0) || numel(m.grid.log_dose) < 2 || any(diff(m.grid.log_dose(:)) <= 0)
    p{end+1} = 'bad grid: log_dose must be finite, increasing, at least 2 points'; return
end
g = m.grid.log_dose(:);
if ~isstruct(m.dose) || ~isfield(m.dose, 'range') || ~vec_(m.dose.range, 2) || ~(m.dose.range(1) > 0 && m.dose.range(2) > m.dose.range(1))
    p{end+1} = 'dose.range must be two positive numbers, low then high';
elseif abs(log(m.dose.range(1)) - g(1)) > 1e-9 || abs(log(m.dose.range(2)) - g(end)) > 1e-9
    p{end+1} = 'dose range does not match the grid';
end
if ~isstruct(m.models) || isempty(fieldnames(m.models)), p{end+1} = 'no models'; return; end
names = fieldnames(m.models);
for k = 1:numel(names)
    for s = model_problems_(m.models.(names{k}), g, FEATURE_SETS)
        p{end+1} = sprintf('model %s: %s', names{k}, s{1}); %#ok<AGROW>
    end
end
end

function p = model_problems_(mm, g, FEATURE_SETS)
p = {};
if ~isstruct(mm) || ~isscalar(mm), p = {'not an object'}; return; end
for f = {'title', 'badge', 'summary'}
    if ~isfield(mm, f{1}) || ~text_(mm.(f{1})), p{end+1} = sprintf('%s missing', f{1}); end %#ok<AGROW>
end
kind = 'dose';
if isfield(mm, 'kind'), kind = mm.kind; end
if ~ischar(kind) || ~any(strcmp(kind, {'dose', 'eta'})), p{end+1} = 'unknown kind'; return; end
if strcmp(kind, 'dose')
    ax = g;
else
    if ~isfield(mm, 'eta_grid') || ~vec_(mm.eta_grid, 0) || numel(mm.eta_grid) < 2 || any(diff(mm.eta_grid(:)) <= 0)
        p{end+1} = 'bad eta grid'; return
    end
    ax = mm.eta_grid(:);
    p = [p, eta_problems_(mm, FEATURE_SETS)];
end
if ~isfield(mm, 'table') || ~isnumeric(mm.table) || ~isequal(size(mm.table), [numel(ax) 5]) || any(~isfinite(mm.table(:))) || ...
        any(mm.table(:) < 0) || any(mm.table(:) > 1)
    p{end+1} = sprintf('bad table (needs %d rows of 5 fractions between 0 and 1)', numel(ax));
elseif any(any(diff(mm.table, 1, 2) < 0))
    p{end+1} = 'quantiles cross';
end
rec = {'rmse_points', 'median_width90_points', 'inside_90', 'inside_50', 'n_targets'};
if isfield(mm, 'record')
    r = mm.record;
    if ~(isstruct(r) && isfield(r, 'label') && text_(r.label) && all(cellfun(@(k) isfield(r, k) && num_(r.(k)), rec)) && ...
            isfield(r, 'dose_only') && isstruct(r.dose_only) && isfield(r.dose_only, 'rmse_points') && num_(r.dose_only.rmse_points))
        p{end+1} = ['record: needs label, ' strjoin(rec, ', ') ' and dose_only.rmse_points'];
    end
elseif isfield(mm, 'test_mice_7_8')
    r = mm.test_mice_7_8;
    if ~(isstruct(r) && all(cellfun(@(k) isfield(r, k) && num_(r.(k)), rec)))
        p{end+1} = ['test_mice_7_8: needs ' strjoin(rec, ', ')];
    end
else
    p{end+1} = 'metadata: needs a record or test_mice_7_8';
end
if isfield(mm, 'limits') && ~texts_(mm.limits), p{end+1} = 'limits: needs a list of texts'; end
if isfield(mm, 'slope_quantiles')
    s = mm.slope_quantiles;
    if ~(isstruct(s) && isfield(s, 'values') && vec_(s.values, 3)), p{end+1} = 'slope quantiles: needs 3 numbers'; end
end
end

function p = eta_problems_(mm, FEATURE_SETS)
% what bubble_update and predict_bubble_core read from a BubbleBeat-type entry: present, finite, the right shape
p = {};
if ~isfield(mm, 'feature_set') || ~ischar(mm.feature_set) || ~any(strcmp(mm.feature_set, FEATURE_SETS))
    p{end+1} = sprintf('feature_set is not one this readout implements (%s)', strjoin(FEATURE_SETS, ', '));
end
if ~isfield(mm, 'coefficients') || ~isfield(mm, 'features') || ~isstruct(mm.coefficients) || ~isstruct(mm.features)
    p{end+1} = 'needs coefficients and features'; return
end
c = mm.coefficients; f = mm.features;
if ~(all(cellfun(@(k) isfield(c, k) && num_(c.(k)), {'beta0', 'beta1', 'gamma', 'u_mean'})) && isfield(c, 'theta') && vec_(c.theta, 2))
    p{end+1} = 'bad coefficients';
end
fc = {'mu_u', 'sd_u', 'mu_z7', 'sd_z7', 'mu_z8', 'sd_z8'};
if ~all(cellfun(@(k) isfield(f, k) && num_(f.(k)), fc)) || any([f.sd_u, f.sd_z7, f.sd_z8] <= 0)
    p{end+1} = 'bad feature constants';
end
if ~isfield(mm, 'dose_range') || ~vec_(mm.dose_range, 2) || ~(mm.dose_range(1) > 0 && mm.dose_range(2) > mm.dose_range(1))
    p{end+1} = 'bad dose range';
end
for q = {'u3c', 'dz7', 'dz8'}
    ok = isfield(f, 'range') && isstruct(f.range) && isfield(f.range, q{1}) && vec_(f.range.(q{1}), 2) && f.range.(q{1})(2) >= f.range.(q{1})(1);
    if ~ok, p{end+1} = sprintf('bad feature range %s', q{1}); end %#ok<AGROW>
end
if ~(isfield(f, 'min_sync_bursts') && isfield(f, 'min_level_bursts') && num_(f.min_sync_bursts) && num_(f.min_level_bursts) && ...
        f.min_sync_bursts >= 3 && f.min_level_bursts >= 1)
    p{end+1} = 'bad burst counts';
end
if ~(isfield(f, 'requires') && isstruct(f.requires) && isfield(f.requires, 'freq_ratios') && vec_(f.requires.freq_ratios, 2) && ...
        isfield(f.requires, 'receiver_hz') && num_(f.requires.receiver_hz) && f.requires.receiver_hz > 0 && ...
        isfield(f.requires, 'receiver_rel_tol') && num_(f.requires.receiver_rel_tol) && f.requires.receiver_rel_tol > 0)
    p{end+1} = 'bad requirements';
end
end

function tf = num_(x)
tf = isnumeric(x) && isscalar(x) && isfinite(x);
end

function tf = vec_(x, n)
% a finite numeric vector (of n elements when n > 0)
tf = isnumeric(x) && isvector(x) && all(isfinite(x(:))) && (n == 0 || numel(x) == n);
end

function tf = text_(x)
tf = ischar(x) && ~isempty(strtrim(x));
end

function tf = texts_(x)
tf = iscellstr(x) && ~isempty(x); %#ok<ISCLSTR>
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
