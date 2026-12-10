function s = nansum(x, dim)
%NANSUM  HARNESS-ONLY stand-in for the Statistics Toolbox function of the same name (see nanmean.m).
if nargin < 2, s = sum(x, 'omitnan'); else, s = sum(x, dim, 'omitnan'); end
end
