function [r, Ravg] = rf_radial_average(Dist, R, dr, nbins)
% Average of R over rings (2D) or shells (3D) of thickness dr, centred on 0, dr, 2*dr, ...
% r is the mean distance of the points of each ring. The first one has only the zero lag.
bin  = round(Dist(:) / dr) + 1;
keep = bin <= nbins + 1;
n    = accumarray(bin(keep), 1, [nbins+1, 1]);
r    = (accumarray(bin(keep), Dist(keep), [nbins+1, 1]) ./ n)';
Ravg = (accumarray(bin(keep), R(keep), [nbins+1, 1]) ./ n)';
end
