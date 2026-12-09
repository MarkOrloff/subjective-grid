function [sqDist, angleRad, onGrid] = grid_angle(dx, dy)
% Squared length and direction of decision vectors (dx, dy) between two options, and whether each lies on the grid.
% Bins are 30 degrees wide and centred on multiples of 30 degrees (bin 0 = 0 deg, ..., bin 11 = 330 deg).
% Even bins lie on the six axes of a hexagonal grid aligned to 0 deg, odd bins lie between them.
% Outputs are row vectors.
sqDist = reshape(dx.^2 + dy.^2, 1, []);
angleRad = reshape(atan2(dy, dx), 1, []);
bin30 = mod(round(mod(rad2deg(angleRad), 360) / 30), 12);
onGrid = mod(bin30, 2) == 0;
end
