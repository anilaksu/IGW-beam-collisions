function conicalSectionsFigure(runDir, H, P, DZ)
%CONICALSECTIONSFIGURE  horizontal sections of the simulated conical waves (head-on collision)
% Re{W}/max|W| of the vertical velocity at omega1 + omega2 on four planes below the
% collision point (interpolated in z), without the sponge layers; dashed rays: directions
% of the maxima of the azimuthal flux distribution of the tube-beam solution (H: result of
% conicalHeadon, or a struct with the fields psi_th and dFdpsi_thd).  DZ: depths z_c - z of
% the four sections (default 0.5, 1, 1.5, 2 lambda_x).
C = dnsColours();  M = readRunMeta(runDir);  xc = M.beam(1).xc;  W = readHarmonic(M.dir, M, 'w', 2);
L = M.Lx/2 - M.input.sponge_x;  zlo = min(M.z) + M.input.sponge_z;
X = M.x - xc(1);  Y = M.y - xc(2);  mx = abs(X) <= L;  my = abs(Y) <= L;
below = M.z <= xc(3) - 0.3 & M.z >= zlo;  Wb = abs(W(mx, my, below));  A = max(Wb(:));
[~, j] = max(H.dFdpsi_thd);  psiPk = abs(H.psi_th(j));
if nargin < 4, DZ = [0.5 1.0 1.5 2.0]; end
h = newFigure(17.8, 5.7);  colormap(C.rdbu);  w0 = 0.205;  gap = 0.012;  x0 = 0.065;
for j = 1:4
    a = axes('Position', [x0 + (j - 1)*(w0 + gap), 0.17, w0, 0.7]);  hold on
    w = interpZ(M, W, xc(3) - DZ(j));  w = w(mx, my)/A;
    pcolor(X(mx), Y(my), real(w).');  shading interp;  caxis([-1 1]);
    for sg = [1 -1], t = sg*psiPk*pi/180;  plot([0 0.95*L*cos(t)], [0 0.95*L*sin(t)], '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 0.7); end
    quiver(-0.93*L, -0.84*L, 0.4*L, 0, 'AutoScale', 'off', 'Color', C.blue, 'LineWidth', 1.3, 'MaxHeadSize', 0.3);  text(-0.93*L, -0.71*L, '\omega_1', 'Color', C.blue);
    quiver(0.93*L, -0.84*L, -0.4*L, 0, 'AutoScale', 'off', 'Color', C.red, 'LineWidth', 1.3, 'MaxHeadSize', 0.3);  text(0.75*L, -0.71*L, '\omega_2', 'Color', C.red);
    plot(0, 0, 'k+', 'MarkerSize', 5);
    axis equal;  xlim([-L L]);  ylim([-L L]);  box on;  styleAxes(a);  tk = 3*floor(L/3);  set(a, 'XTick', -tk:tk:tk, 'YTick', -tk:tk:tk, 'Layer', 'top');
    xlabel('(x-x_c)/\lambda_x');  if j == 1, ylabel('(y-y_c)/\lambda_x'); else, set(a, 'YTickLabel', []); end
    title(sprintf('(%s) z_c-z=%.1f\\lambda_x', 'a' + j - 1, DZ(j)), 'FontSize', 9.5, 'FontWeight', 'normal');
end
colourBar([x0 + 4*(w0 + gap) + 0.005, 0.17, 0.011, 0.7], C.rdbu, [-1 1], [-1 0 1], 'Re\{W\}/max|W|');
saveFigure(h, P, 'ConicalSections', 17.8, 5.7);
fprintf('    max |W_s| below the collision = %.3e, peak direction of the theory = %.1f deg\n', A, psiPk);
end
