function B = imdilate(A, se)
%IMDILATE  HARNESS-ONLY stand-in for the Image Processing Toolbox's imdilate on a volume with one non-zero voxel (MoveToImager).
B = cast(convn(double(A ~= 0), double(se), 'same') > 0, 'like', A);
end
