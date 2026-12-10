function se = strel(shape, r)
%STREL  HARNESS-ONLY stand-in for the Image Processing Toolbox's strel('sphere', r) (MoveToImager draws the focus with it).
if ~strcmpi(shape, 'sphere'), error('strel stand-in: only ''sphere'''); end
[x, y, z] = ndgrid(-r:r);
se = (x.^2 + y.^2 + z.^2) <= r^2;
end
