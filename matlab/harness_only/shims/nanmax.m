function varargout = nanmax(varargin)
%NANMAX  HARNESS-ONLY stand-in for the Statistics Toolbox function of the same name (see nanmean.m): max already omits NaN.
%   Used by the NewScopeTool trial (ScopeToolController calls it). Never installed on the lab PC.
[varargout{1:max(nargout, 1)}] = max(varargin{:});
end
