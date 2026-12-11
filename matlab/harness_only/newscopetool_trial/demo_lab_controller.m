function demo_lab_controller(NST, REPLAY, withReadout, cycle, nTargets)
%DEMO_LAB_CONTROLLER  HARNESS-ONLY, for a person to watch. The lab's NewScopeTool controller on a scratch copy (NST, made by
%   scripts/demo_lab_controller.py) with the emulated scope, AWGs and motor serving Mouse 7's recorded session, and one
%   SONICATE press fired on target 1. withReadout false: the lab's controller and decider as they are ("before"); true: the
%   readout installed, the dose decider selected and the pop-up open ("after"). Run it from MATLAB's desktop; the windows
%   stay open when it returns. Nothing here is installed on the lab PC.
if nargin < 3, withReadout = false; end
if nargin < 4, cycle = 0.5; end
if nargin < 5, nTargets = 1; end
HERE = fileparts(mfilename('fullpath'));
MAT = fileparts(fileparts(HERE));
OUT = fullfile(tempdir, 'nst_demo_out'); if exist(OUT, 'dir'), rmdir(OUT, 's'); end
mkdir(OUT); mkdir(fullfile(OUT, 'data'));
setenv('COMPUTERNAME', 'PHS011269');                      % the lab's simulate-mode branch of NewScopeToolStart
addpath(HERE); addpath(MAT, '-end');
if isempty(which('nanmean')), addpath(fullfile(MAT, 'harness_only', 'shims')); end
cd(NST);
NewScopeToolStart;
global parameters niscope AWG posx handles EMU %#ok<GVMIS>
addpath(HERE);                                            % the stand-ins ahead of the lab's device folders
fid1 = fopen(fullfile(OUT, 'awg1_commands.txt'), 'w'); fid2 = fopen(fullfile(OUT, 'awg2_commands.txt'), 'w');
niscope.Scope = 'niScope simulate';
AWG.TWOAWG = 1;
if ~isfield(AWG, 'AWG1'), AWG.curAWG = 1; AWG.AWG1 = AWG; AWG.AWG2 = AWG; end
ScriptTemplate_H3_trial;
global parameters niscope AWG handles posx %#ok<GVMIS,REDEFGG>
AWG.TWOAWG = 1;
handles.obj = fid1; handles.obj1 = fid1; handles.obj2 = fid2;
if ~isfield(handles, 'Scopeobj'), handles.Scopeobj = []; end
niscope.Scope = 'PicoScope3403Dn';
if ~isfield(posx, 'obj'), posx.obj = []; end
if ~isfield(posx, 'scale') || isempty(posx.scale), posx.scale = 400 / 2.54; end
if ~isfield(posx, 'speed') || isempty(posx.speed), posx.speed = 2000; end
if ~isfield(posx, 'M123') || numel(posx.M123) < 3, posx.M123 = [0 0 0]; end
parameters.Cycle = cycle;                                 % slower than the trial's 0.05 s, so it can be watched
if withReadout
    parameters.CONTROLLERNAME = 'ScopeTool_Decider_Dose';
    parameters.NMmaxDose = inf;
    parameters.NMDoseF0 = AWG.AWG1.Frequency;
    ScopeTool_Decider_Dose;
end
% the emulated scope's data, as run_newscopetool_trial.m sets it up
R = load(REPLAY); R = R.R;
df = niscope.freqaxis(2) - niscope.freqaxis(1);
EMU = struct('R', R, 'idx', round(R.f(:) / df) + 1, 'dummy_scale', 1, 'served_dummy', 0, 'served_burst', 0, ...
             'served_beyond', 0, 'motor_commands', 0, 'armed', 0, 'stop_at', [], 'stops', 0, 'dialogs', {{}});
EMU.floor = median(R.NMPREs(:)) * (0.5 + rand(RandStream('mt19937ar', 'Seed', 7), niscope.ffsize, 1));
src = splitlines(fileread(fullfile(NST, 'ScopeToolController.m')));
calls = find(contains(src, 'MyniScopeReadFFTnew('));
gd = find(startsWith(strtrim(src), 'case ''getDummys'''), 1);
nx = find(startsWith(strtrim(src), 'case ') & (1:numel(src))' > gd, 1);
EMU.dummy_line = calls(calls > gd & calls < nx);
EMU.son_line = calls(calls < gd);
if withReadout, DeliveryPredictorTool('Open'); end
nTargets = min(max(round(nTargets), 1), numel(unique(R.Sub_Sonication_Index)));
set(handles.XYZList, 'Value', 1:nTargets);   % one press over targets 1..nTargets, fired one after another
fprintf('\n=== firing SONICATE on targets 1-%d (%d bursts each, one every %.1f s; %s) ===\n', nTargets, parameters.NBurstsForSonication, cycle, ...
        ternary_(withReadout, 'with the delivery readout', 'the lab''s controller as it is'));
ScopeToolController('start_stop');
fprintf('=== press finished; the windows stay open ===\n');
end
function s = ternary_(c, a, b)
if c, s = a; else, s = b; end
end
