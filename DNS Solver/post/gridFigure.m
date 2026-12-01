function gridFigure(runDir, P)
%GRIDFIGURE  grid and sponge layers of the collision simulations
% Vertical section y = L_y/2 of the domain: damping rate s(x, z)/s_0 of the sponge layers, grid
% lines through every second Fourier point in x and every second Gauss-Lobatto-Legendre point in z
% (clustered towards the walls) and the inner edge of the sponge layers (dashed).
% Compatible with MATLAB R2015a and Octave.
M = readRunMeta(runDir);  C = dnsColours();  in = M.input;
Lx = M.Lx;  Ly = M.Ly;  z = M.z;  x = (0:M.Nx)*Lx/M.Nx;
wx = in.sponge_x;  wy = in.sponge_y;  wz = in.sponge_z;  zb = min(z);  zt = max(z);  zc = (zb + zt)/2;
prof = @(d, w) (d < w).*(min(max(1 - d/w, 0), 1)).^2.*(3 - 2*min(max(1 - d/w, 0), 1));
damp = @(X, Y, Z) max(max(prof(min(X, Lx - X), wx), prof(min(Y, Ly - Y), wy)), prof(0.5*M.Lz - abs(Z - zc), wz));
cmap = C.ylorbr(round(0.08*255) + 1:round(0.88*255) + 1, :);
h = newFigure(8.6, 7.4);  colormap(cmap);
bx = axes('Position', [0.13 0.33 0.82 0.64]);  hold on
[X, Z] = ndgrid(linspace(0, Lx, 451), linspace(zb, zt, 301));
pcolor(X, Z, damp(X, 0.5*Ly + 0*X, Z));  shading interp;  caxis([0 1]);
for xi = x(1:2:end), plot([xi xi], [zb zt], 'Color', [0.3 0.3 0.3], 'LineWidth', 0.2); end
for zi = z(1:2:end).', plot([0 Lx], [zi zi], 'Color', [0.3 0.3 0.3], 'LineWidth', 0.2); end
plot([wx Lx - wx Lx - wx wx wx], [zb + wz zb + wz zt - wz zt - wz zb + wz], '--', 'Color', C.sponge, 'LineWidth', 0.9);
axis equal;  xlim([0 Lx]);  ylim([zb zt]);  box on;  styleAxes(bx);  set(bx, 'FontSize', 8)
xlabel('x/\lambda_x');  ylabel('z/\lambda_x');
colourBar([0.20 0.16 0.68 0.03], cmap, [0 1], [0 0.5 1], 'sponge damping rate s/s_0', true);
saveFigure(h, P, 'Grid', 8.6, 7.4);
dz = abs(diff(z));
fprintf('    Nx = %d, Ny = %d, P = %d; GLL spacing %.2e (walls) to %.3f (centre), Fourier %.4f\n', M.Nx, M.Ny, numel(z) - 1, min(dz), max(dz), Lx/M.Nx);
end

function boxEdges(x0, x1, y0, y1, z0, z1, st)
X = [x0 x1];  Y = [y0 y1];  Z = [z0 z1];
for a = 1:2, for b = 1:2
    plot3(X, Y([a a]), Z([b b]), st{:});  plot3(X([a a]), Y, Z([b b]), st{:});  plot3(X([a a]), Y([b b]), Z, st{:});
end, end
end
