function motherWaves3DFigure(sbRun, colRun, P)
%MOTHERWAVES3DFIGURE  three-dimensional view of the simulated mother waves
% (a) single omega1 beam: envelope |W| = e^(-1/2) max|W| (translucent) and wave crests
%     Re{W} = 0.5 max|W| of the time-harmonic vertical velocity in the interior of the
%     domain, the ray from the centre of the forcing region and the forcing region
%     (sphere of radius sigma);
% (b) |W|/max|W| on the planes normal to the ray at s = 0, 2, 4, 6 lambda_x, with the
%     e^(-1/2) contours of the simulation (white), of the laterally dispersed beam (dashed)
%     and of the tube beam (dotted);
% (c) the two mother waves of the right-angle collision of configuration A: envelopes
%     |W| = e^(-1/2) max|W| of the omega1 (blue) and omega2 (red) harmonics.
C = dnsColours();  h = newFigure(17.8, 12.7);
M = readRunMeta(sbRun);  S = singleBeamTheory(M);  xc = S.xc;  c = S.c;  sig = S.sig;  d = S.d;
W = readHarmonic(M.dir, M, 'w', 0);  Wn = max(abs(W(:)));  W = W/Wn;  in = M.input;
lim = [M.x(1) + in.sponge_x, M.x(1) + M.Lx - in.sponge_x; M.y(1) + in.sponge_y, M.y(1) + M.Ly - in.sponge_y; ...
       min(M.z) + in.sponge_z, max(M.z) - in.sponge_z];
[V, x, y, z] = uniformBlock(M, real(W), lim);  Va = uniformBlock(M, abs(W), lim);
ax = axes('Position', [0.02 0.42 0.46 0.56]);  hold on
isoPatch(Va, x, y, z, exp(-0.5), C.blue, 0.18);  isoPatch(V, x, y, z, 0.5, C.red, 0.7);
sphereWire(xc - d*c, sig);
t = linspace(-d, 6.5, 50).';  Pr = bsxfun(@plus, xc, t*c);  plot3(Pr(:, 1), Pr(:, 2), Pr(:, 3), 'k--', 'LineWidth', 0.8);
for s0 = 0:2:6
    q = xc + s0*c;  plot3(q(1), q(2), q(3), 'k.', 'MarkerSize', 8);
    text(q(1), q(2), q(3) + 0.35, sprintf('s=%d', s0), 'FontSize', 8, 'HorizontalAlignment', 'center');
end
style3d(ax, lim);  view(-32, 18);  lighting gouraud;  camlight headlight
text(0.02, 0.97, '(a) single \omega_1 beam', 'Units', 'normalized', 'FontSize', 9)
% (b)
[ey, n] = rayFrame(c);  ge = linspace(-2, 2, 61);  gz = linspace(-3, 3, 91);  [E, Z] = ndgrid(ge*sig, gz*sig);
s0s = 0:2:6;
for j = 1:4
    a = axes('Position', [0.07 + (j - 1)*0.215, 0.07, 0.19, 0.2]);  hold on
    Pp = bsxfun(@plus, xc + s0s(j)*c, E(:)*n + Z(:)*ey);
    o = rbfInterp(M, {W}, Pp);  Wd = abs(reshape(o{1}, size(E)));
    Wt = abs(reshape(S.theory(Pp), size(E)));  Wb = abs(reshape(S.theory(Pp, 'tube'), size(E)));
    pcolor(Z/sig, E/sig, Wd);  shading interp;  caxis([0 1]);  colormap(C.magmaR);
    contour(Z/sig, E/sig, Wd/max(Wd(:)), exp(-0.5)*[1 1], 'LineColor', 'w', 'LineWidth', 0.9);
    contour(Z/sig, E/sig, Wt/max(Wt(:)), exp(-0.5)*[1 1], '--', 'LineColor', [0 0.8 0.8], 'LineWidth', 0.8);
    contour(Z/sig, E/sig, Wb/max(Wb(:)), exp(-0.5)*[1 1], ':', 'LineColor', [0.6 0.6 0.6], 'LineWidth', 0.7);
    axis equal;  xlim([-3 3]);  ylim([-2 2]);  box on;  styleAxes(a);  set(a, 'XTick', -3:3, 'YTick', -2:2:2, 'FontSize', 7.5, 'Layer', 'top');
    title(sprintf('s=%d\\lambda_x', s0s(j)), 'FontSize', 8);  xlabel('\zeta/\sigma', 'FontSize', 8);
    if j == 1, ylabel('\eta/\sigma', 'FontSize', 8); else, set(a, 'YTickLabel', []); end
end
annotation('textbox', [0.01 0.30 0.8 0.04], 'String', '(b) |W|/max|W| on the planes normal to the ray of (a)', ...
           'LineStyle', 'none', 'FontSize', 9, 'FontName', 'Times');
colourBar([0.935 0.07 0.01 0.2], C.magmaR, [0 1], [0 0.5 1], '');
% (c)
M2 = readRunMeta(colRun);  in2 = M2.input;  xc2 = M2.beam(1).xc;
lim2 = [M2.x(1) + in2.sponge_x, M2.x(1) + M2.Lx - in2.sponge_x; M2.y(1) + in2.sponge_x, M2.y(1) + M2.Ly - in2.sponge_x; ...
        min(M2.z) + in2.sponge_z, max(M2.z) - in2.sponge_z];
ax2 = axes('Position', [0.52 0.42 0.46 0.56]);  hold on;  cols = {C.blue, C.red};
for i = 1:2
    Wi = abs(readHarmonic(M2.dir, M2, 'w', i - 1));  [V2, x2, y2, z2] = uniformBlock(M2, Wi/max(Wi(:)), lim2);
    isoPatch(V2, x2, y2, z2, exp(-0.5), cols{i}, 0.35);
    b = M2.beam(i);  cgh = b.cg/norm(b.cg);  sphereWire(b.xg, b.sigma);
    t = linspace(0, norm(xc2 - b.xg) + 2, 40).';  Pr = bsxfun(@plus, b.xg, t*cgh);
    plot3(Pr(:, 1), Pr(:, 2), Pr(:, 3), 'k--', 'LineWidth', 0.7);
end
plot3(xc2(1), xc2(2), xc2(3), 'k+', 'MarkerSize', 6);
style3d(ax2, lim2);  view(-40, 22);  lighting gouraud;  camlight headlight
text(0.02, 0.97, '(c) mother waves of the collision, \phi=90^\circ', 'Units', 'normalized', 'FontSize', 9)
saveFigure(h, P, 'MotherWaves3D', 17.8, 12.7);
end

function isoPatch(V, x, y, z, level, col, alpha)
% isosurface of V(ix, iy, iz) on the grid x, y, z
[X, Y, Z] = meshgrid(x, y, z);
fv = isosurface(X, Y, Z, permute(V, [2 1 3]), level);
if isempty(fv.vertices), return; end
patch(fv, 'FaceColor', col, 'EdgeColor', 'none', 'FaceAlpha', alpha);
end

function sphereWire(c, R)
[u, v] = ndgrid(linspace(0, 2*pi, 25), linspace(0, pi, 13));
X = c(1) + R*cos(u).*sin(v);  Y = c(2) + R*sin(u).*sin(v);  Z = c(3) + R*cos(v);
mesh(X, Y, Z, 'EdgeColor', [0.45 0.45 0.45], 'FaceColor', 'none', 'LineWidth', 0.3);
end

function style3d(ax, lim)
xlim(lim(1, :));  ylim(lim(2, :));  zlim(lim(3, :));  axis equal;  axis vis3d;  box on;  grid off
set(ax, 'FontSize', 7.5, 'Color', [0.97 0.97 0.97]);
xlabel('x/\lambda_x');  ylabel('y/\lambda_x');  zlabel('z/\lambda_x');
end
