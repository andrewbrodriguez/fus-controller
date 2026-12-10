function s = nanstd(x, flag, dim)
%NANSTD  HARNESS-ONLY stand-in for the Statistics Toolbox function of the same name (see nanmean.m).
%   Used by the NewScopeTool trial (ScopeToolController calls it). Never installed on the lab PC.
if nargin < 2 || isempty(flag), flag = 0; end
if nargin < 3, s = std(x, flag, 'omitnan'); else, s = std(x, flag, dim, 'omitnan'); end
end
