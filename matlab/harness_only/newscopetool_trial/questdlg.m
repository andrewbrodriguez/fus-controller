function answer = questdlg(qstring, title, varargin) %#ok<INUSL>
%QUESTDLG  HARNESS-ONLY stand-in for MATLAB's modal question dialog (never installed on the lab PC).
%   The controller asks "Number of targets changed. Data will cleared. Continue?" at SONICATE when the target list no longer
%   has NumberOfSubSonications rows (ScopeToolController.m line 237); the operator's click is emulated as 'Yes'. Any other
%   question gets the dialog's default button (the last argument, as questdlg does). Every question is kept in EMU.dialogs.
global EMU %#ok<GVMIS>
answer = varargin{end};
if contains(qstring, 'Number of targets changed'), answer = 'Yes'; end
if isstruct(EMU) && isfield(EMU, 'dialogs'), EMU.dialogs{end+1} = qstring; end
end
