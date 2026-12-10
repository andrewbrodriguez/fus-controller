function m = nanmean(x, dim)
%NANMEAN  HARNESS-ONLY stand-in for the Statistics Toolbox function of the same name, so the lab's ScopeTool_Decider.m can run on a
%   machine without that toolbox (check_real_decider.m adds this folder to the path only when the real one is missing).
%   Never installed on the lab PC.
if nargin < 2, m = mean(x, 'omitnan'); else, m = mean(x, dim, 'omitnan'); end
end
