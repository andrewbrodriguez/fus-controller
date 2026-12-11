function T = export_training_rows(files, varargin)
%EXPORT_TRAINING_ROWS  One row per target of saved NewScopeTool sessions, in the columns a model refit reads.
%
%   T = export_training_rows('C:\data\data_20261215_101500.mat', 'Mouse', 11)
%   T = export_training_rows({f1, f2}, 'Mouse', [11 12], 'CSV', 'rows.csv')
%
%   For every target (SSN) of every file, worked out with the readout's own code and as the readout showed it at the target's
%   last burst: the dose (dose_update.m, from the baselines ScopeTool_Decider_Dose stored) and BubbleBeat's three causal
%   features u3c, dz7, dz8 (bubble_update.m, given the session's columns up to that burst and no later one). So the numbers a
%   refit is fit on are the numbers the model will be shown live: they cannot differ by a second implementation. The columns,
%   in this order (scripts/fit_delivery_model.py and final_model/retrain.py read the first nine by name):
%
%       mouse target order dose k n u3c dz7 dz8     then, for your eyes:
%       ssn bursts hh_rel hh_rel_bursts z7 z8 sync_bursts valid why file models_sha
%
%   mouse, k and n are left empty on purpose: the animal and the histology's cell counts (k GFP+ cells of n cells counted in
%   the target's region) are not in a session file. Fill them in, then append the rows to data/delivery_training_targets.csv
%   (or to the table of the model you are replacing) and run scripts/fit_delivery_model.py. 'Mouse' (one id per file) fills the
%   mouse column; leave it out and you must. target is the SSN; two files of one mouse need their targets renumbered, the fit
%   refuses a (mouse, target) that appears twice. order is the target's firing order in the file.
%
%   valid is 1 when the row is fit for training: the settings check passes (delivery_guard: carrier, bin width, zero-volt bursts,
%   linear spectra), BubbleBeat's settings are as it was fit on, the target has a dose, a level (a first burst at the goal) and
%   at least the model's min_sync_bursts bursts with both levels. why says what is wrong with a row that is not. Rows that are
%   not valid are written too, so that you see them; drop them before fitting. A row whose in-range test failed is still valid:
%   it is data the model was not fit on, which is what a refit is for.
%
%   Use the models file that is installed, and refit with that same file as --base: u3c, dz7 and dz8 are standardised with the
%   constants in it, and models_sha says which file did it. Options: 'CSV' path (also write the table to a file), 'ModelsFile'
%   path, 'Quiet' true. Reads files, writes only the CSV you name, changes no global. Needs the readout's files on the path and
%   base MATLAB. A file saved with the controller's 'Save' (one location) holds one target's spectra and is refused; use 'SaveAll'.

opt = struct('Mouse', [], 'CSV', '', 'ModelsFile', '', 'Quiet', false);
for k = 1:2:numel(varargin), opt.(varargin{k}) = varargin{k+1}; end
if ischar(files) || isstring(files), files = cellstr(files); end
if isempty(opt.ModelsFile), [models, msg, sha] = load_delivery_models(); else, [models, msg, sha] = load_delivery_models(opt.ModelsFile); end
if isempty(models), error('export_training_rows:models', 'models file: %s', msg); end
mm = [];
names = fieldnames(models.models);
for q = 1:numel(names)
    c = models.models.(names{q});
    if isfield(c, 'kind') && strcmp(c.kind, 'eta'), mm = c; break; end
end
if isempty(mm), error('export_training_rows:models', 'the models file holds no BubbleBeat-type model, so there are no features to export'); end
mouse_of = nan(1, numel(files));
if ~isempty(opt.Mouse)
    if isscalar(opt.Mouse), mouse_of(:) = opt.Mouse; elseif numel(opt.Mouse) == numel(files), mouse_of = double(opt.Mouse(:)'); else
        error('export_training_rows:mouse', '''Mouse'' needs one id per file (%d files)', numel(files));
    end
end

R = struct('mouse', {}, 'target', {}, 'order', {}, 'dose', {}, 'k', {}, 'n', {}, 'u3c', {}, 'dz7', {}, 'dz8', {}, 'ssn', {}, ...
           'bursts', {}, 'hh_rel', {}, 'hh_rel_bursts', {}, 'z7', {}, 'z8', {}, 'sync_bursts', {}, 'valid', {}, 'why', {}, ...
           'file', {}, 'models_sha', {});
for fi = 1:numel(files)
    f = files{fi};
    L = load(f);
    if isfield(L, 'curparameters'), P = L.curparameters;
    elseif isfield(L, 'parameters'), P = L.parameters;
    else, error('export_training_rows:file', '%s holds neither curparameters nor parameters', f);
    end
    scope = struct();
    if isfield(L, 'curniscope'), scope = L.curniscope; elseif isfield(L, 'niscope'), scope = L.niscope; end
    ssn = double(P.Sub_Sonication_Index(:)');
    if size(P.NMs, 2) ~= numel(ssn)
        error('export_training_rows:onelocation', '%s: only one location was saved (Save); training rows need SaveAll', f);
    end
    used = isfinite(ssn) & ssn >= 1;
    if ~any(used), continue; end
    big = find(used, 1, 'last');
    ks = unique(round(ssn(used)));
    first = arrayfun(@(k) find(round(ssn) == k, 1), ks);
    [~, byfirst] = sort(first);
    order = zeros(size(ks)); order(byfirst) = 1:numel(ks);
    eng = dose_update('step', dose_update('new'), P, big);
    for q = 1:numel(ks)
        k = ks(q);
        cols = find(round(ssn) == k);
        last = cols(end);
        d = dose_update('dose', eng, k);
        F = bubble_update(P, last, mm);
        why = {};
        why = [why, delivery_guard(models, P, eng, k, scope)];                                        %#ok<AGROW>
        why = [why, F.problems];                                                                      %#ok<AGROW>
        if ~(isfinite(d) && d > 0), why{end+1} = 'no dose (no usable baseline for this target)'; end %#ok<AGROW>
        if ~F.level_on(last), why{end+1} = 'no level yet (no burst reached the goal)'; end           %#ok<AGROW>
        if ~F.sync_on(last)
            why{end+1} = sprintf('only %d bursts with both levels (the model needs %d)', F.n_valid(last), mm.features.min_sync_bursts); %#ok<AGROW>
        end
        r = struct('mouse', mouse_of(fi), 'target', k, 'order', order(q), 'dose', d, 'k', NaN, 'n', NaN, 'u3c', F.u3c(last), ...
                   'dz7', F.dz7(last), 'dz8', F.dz8(last), 'ssn', k, 'bursts', numel(cols), 'hh_rel', F.t_hh_rel(k), ...
                   'hh_rel_bursts', F.t_n_after(k), 'z7', F.t_z7(k), 'z8', F.t_z8(k), 'sync_bursts', F.n_valid(last), ...
                   'valid', isempty(why), 'why', strjoin(why, '; '), 'file', f, 'models_sha', sha(1:min(12, end)));
        R(end+1) = r; %#ok<AGROW>
    end
end

T = struct2table(R);
if ~isempty(opt.CSV), write_csv_(R, opt.CSV); end
if ~opt.Quiet
    fprintf('export_training_rows: %d targets from %d file(s), %d valid%s\n', numel(R), numel(files), nnz([R.valid]), ...
            iff_(isempty(opt.CSV), '', [', written to ' opt.CSV]));
    for i = find(~[R.valid])
        fprintf('  not valid: target %d of %s: %s\n', R(i).target, R(i).file, R(i).why);
    end
end
end

function write_csv_(R, path)
cols = {'mouse', 'target', 'order', 'dose', 'k', 'n', 'u3c', 'dz7', 'dz8', 'ssn', 'bursts', 'hh_rel', 'hh_rel_bursts', 'z7', 'z8', ...
        'sync_bursts', 'valid', 'why', 'file', 'models_sha'};
fid = fopen(path, 'w');
if fid < 0, error('export_training_rows:csv', 'cannot write %s', path); end
cleaner = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', strjoin(cols, ','));
for i = 1:numel(R)
    parts = cell(1, numel(cols));
    for j = 1:numel(cols)
        v = R(i).(cols{j});
        if ischar(v)
            parts{j} = ['"' strrep(v, '"', '""') '"'];
        elseif islogical(v)
            parts{j} = sprintf('%d', v);
        elseif ~isfinite(v)
            parts{j} = '';
        else
            parts{j} = sprintf('%.17g', v);
        end
    end
    fprintf(fid, '%s\n', strjoin(parts, ','));
end
end

function v = iff_(c, a, b)
if c, v = a; else, v = b; end
end
