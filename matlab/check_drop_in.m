function r = check_drop_in(models_file, varargin)
%CHECK_DROP_IN  Does a models file work when it is dropped next to the readout's files? (a test of ours; never installed)
%
%   r = check_drop_in('C:\...\new_models.json')
%   r = check_drop_in(file, 'Mouse', 8)
%
%   Copies the files the installer puts in the lab's folder (scripts/install_newscopetool_readout.py FILES) into a scratch
%   folder, puts `models_file` there as delivery_models.json, makes that folder the current one (MATLAB looks there before the
%   path, so the scratch copies are the ones that run, as the lab's own folder would be) and replays a mouse through the dose
%   decider and the pop-up the way the controller calls them, with the file's first model. Nothing outside the scratch folder is
%   read except the replay and the harness. This is what the lab does with a retrained file, so it is what a retrain is tested by
%   (tests/test_fit_delivery_model.py runs it on the output of scripts/fit_delivery_model.py).
%
%   r.pass is 1 when: the file loads; the scratch copies are the ones that ran (not matlab/'s); the replay finished without an error
%   from either the decider or the window and both stayed on; the stored NMDoseInfo names this file's SHA-256; and the prediction
%   is there (state 1) on most bursts after the first target's 50th, with the five quantiles in order wherever it is.
%   The numbers are NOT compared with the Python answers (a retrained file has other numbers): that is what run_checks does for
%   the shipped file.

opt = struct('Mouse', 7);
for k = 1:2:numel(varargin), opt.(varargin{k}) = varargin{k+1}; end
here = fileparts(mfilename('fullpath'));
files = {'DeliveryPredictorTool.m', 'ScopeTool_Decider_Dose.m', 'dose_update.m', 'predict_delivery_core.m', 'bubble_update.m', ...
         'predict_bubble_core.m', 'delivery_guard.m', 'delivery_text.m', 'load_delivery_models.m', 'export_training_rows.m', ...
         'check_session_file.m'};
r = struct('pass', false, 'loaded', false, 'msg', '', 'sha12', '', 'scratch_used', false, 'models', {{}}, 'model', '', ...
           'n_bursts', 0, 'hook_errors', NaN, 'window_on', false, 'decider_on', false, 'info_sha_ok', false, ...
           'frac_ok', NaN, 'quantiles_ordered', false, 'why', '');
tmp = tempname;
mkdir(tmp);
old_dir = pwd;
had_here = any(strcmp(strsplit(path, pathsep), here));
cleaner = onCleanup(@() leave_(tmp, old_dir, here, had_here));
for k = 1:numel(files), copyfile(fullfile(here, files{k}), tmp); end
copyfile(models_file, fullfile(tmp, 'delivery_models.json'));
addpath(here);                                           % the harness and the replay files; the scratch copies come first from the current folder
cd(tmp);
rehash;
clear DeliveryPredictorTool ScopeTool_Decider_Dose

[m, msg, sha] = load_delivery_models();
r.loaded = ~isempty(m); r.msg = msg; r.sha12 = sha(1:min(12, end));
r.scratch_used = strcmp(which('load_delivery_models'), fullfile(tmp, 'load_delivery_models.m')) && ...
                 strcmp(which('ScopeTool_Decider_Dose'), fullfile(tmp, 'ScopeTool_Decider_Dose.m'));
if ~r.loaded, r.why = ['the file is refused: ' msg]; return; end
r.models = fieldnames(m.models)';
r.model = r.models{1};

o = sim_replay_newscopetool(opt.Mouse, 'Decider', 'dose', 'Hook', true, 'OpenWindow', true, 'Visible', 'off', ...
                            'Verify', false, 'Model', '', 'ReturnParameters', true);
S = DeliveryPredictorTool('State');
P = o.parameters_final;
r.n_bursts = o.n_bursts;
r.hook_errors = o.hook_errors;
r.window_on = ~S.disabled;
r.decider_on = isfield(P, 'NMDoseInfo') && isstruct(P.NMDoseInfo) && isfield(P.NMDoseInfo, 'models_sha256') && ...
               strcmp(P.NMDoseInfo.models_sha256(1:min(12, end)), r.sha12);
r.info_sha_ok = r.decider_on;
st = P.NMDoseState(:)'; q = P.NMDeliveryQ;
seen = isfinite(P.Sub_Sonication_Index(:)');
late = seen & P.Burst_Number(:)' >= 50;
r.frac_ok = mean(st(late) == 1);
ok1 = st == 1;
r.quantiles_ordered = ~any(ok1) || (all(all(isfinite(q(:, ok1)))) && ~any(any(diff(q(:, ok1), 1, 1) < 0)));
fails = {};
if ~r.scratch_used, fails{end+1} = 'the readout files that ran were not the scratch copies'; end
if r.hook_errors ~= 0, fails{end+1} = sprintf('%d error(s) reached the hook', r.hook_errors); end
if ~r.window_on, fails{end+1} = ['the window switched itself off: ' S.msg]; end
if ~r.decider_on, fails{end+1} = 'NMDoseInfo does not name this file''s SHA-256 (the decider was off)'; end
if ~(r.frac_ok >= 0.5), fails{end+1} = sprintf('a prediction on only %.0f%% of the bursts after the 50th of a target', 100 * r.frac_ok); end
if ~r.quantiles_ordered, fails{end+1} = 'quantiles missing or out of order'; end
r.why = strjoin(fails, '; ');
r.pass = isempty(fails);
end

function leave_(tmp, old_dir, here, had_here)
cd(old_dir);
if ~had_here, try, rmpath(here); catch, end, end
try, rehash; catch, end
clear DeliveryPredictorTool ScopeTool_Decider_Dose
try, rmdir(tmp, 's'); catch, end
end
