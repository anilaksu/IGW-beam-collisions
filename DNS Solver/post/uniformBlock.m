function [V, x, y, z] = uniformBlock(M, F, box)
%UNIFORMBLOCK  field F(ix, iy, iz) on a uniform grid inside box = [x0 x1; y0 y1; z0 z1]
% (grid points in x and y, spacing dx in z, interpolation in z with interpZ); V(ix, iy, iz)
ix = find(M.x >= box(1, 1) & M.x <= box(1, 2));  iy = find(M.y >= box(2, 1) & M.y <= box(2, 2));
dx = M.x(2) - M.x(1);  z = box(3, 1):dx:(box(3, 2) + 1e-9);
V = zeros(numel(ix), numel(iy), numel(z));
for j = 1:numel(z), a = interpZ(M, F, z(j));  V(:, :, j) = a(ix, iy); end
x = M.x(ix);  y = M.y(iy);
end
