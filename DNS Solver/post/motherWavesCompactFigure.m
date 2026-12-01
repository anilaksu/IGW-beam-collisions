function motherWavesCompactFigure(res, P)
%MOTHERWAVESCOMPACTFIGURE  simulated mother waves vs. the theory (manuscript figure)
% (a) Re{W}/A0 of the first run on the vertical plane of its ray, with the contour
%     |W| = e^(-1/2) A0 of the simulation (solid) and of the theory with lateral dispersion
%     (dashed); (b) the same on the plane normal to the ray at s = s_x, with the contours
%     e^(-2) and e^(-1/2); (c) relative L2 error of W on the effective cross-sections for all
%     runs, with respect to the theory with lateral dispersion (solid) and to the tube beam
%     (dashed).  res: results of motherWaves.
C = dnsColours();  cols = {C.blue, C.red, [0.333 0.188 0.553], [0.851 0.510 0.169]};
h = newFigure(17.8, 6.0);  colormap(C.rdbu);
R = res(1);  A0 = R.A0;  sig = R.sig;  num = R.num;
a = axes('Position', [0.065 0.17 0.30 0.74]);  hold on
pcolor(R.xi, R.zz, real(R.Wv).'/A0);  shading interp;  caxis([-1.1 1.1]);
contour(R.xi, R.zz, abs(R.Wv).'/A0, exp(-0.5)*[1 1], 'LineColor', 'k', 'LineWidth', 0.7);
Wt = abs(R.Wvt).'/A0;  Wt(isnan(Wt)) = 0;  contour(R.xi, R.zz, Wt, exp(-0.5)*[1 1], '--', 'LineColor', C.orange, 'LineWidth', 0.8);
plot(-R.d*dot(R.c, R.ch), -R.d*R.c(3), 'ko', 'MarkerSize', 3, 'MarkerFaceColor', 'w');
plot(num.s_x*dot(R.c, R.ch), num.s_x*R.c(3), '+', 'Color', C.blue, 'MarkerSize', 5, 'LineWidth', 1);
axis equal;  xlim([-4.5 7.5]);  ylim([-3 4.4]);  box on;  styleAxes(a);  set(a, 'XTick', [-4 0 4], 'Layer', 'top');
xlabel('\xi/\lambda_x');  ylabel('(z-z_c)/\lambda_x')
a = axes('Position', [0.445 0.17 0.17 0.74]);  hold on;  gv = R.gv/sig;
pcolor(gv, gv, real(R.Wc).'/A0);  shading interp;  caxis([-1.1 1.1]);  pk = max(abs(R.Wct(:)));
contour(gv, gv, abs(R.Wc).'/pk, [exp(-2) exp(-0.5)], 'LineColor', 'k', 'LineWidth', 0.7);
contour(gv, gv, abs(R.Wct).'/pk, [exp(-2) exp(-0.5)], '--', 'LineColor', C.orange, 'LineWidth', 0.8);
t = linspace(0, 2*pi, 100);  plot(2*cos(t), 2*sin(t), 'Color', C.blue, 'LineWidth', 0.8);
axis equal;  xlim([-2.2 2.2]);  ylim([-2.2 2.2]);  box on;  styleAxes(a);  set(a, 'Layer', 'top');
xlabel('\zeta/\sigma');  ylabel('\eta/\sigma');  text(0.04, 0.92, sprintf('s=%d\\lambda_x', num.s_x), 'Units', 'normalized', 'FontSize', 8)
a = axes('Position', [0.69 0.17 0.30 0.74]);  hold on;  hl = zeros(1, numel(res));  emax = 0;
for j = 1:numel(res)
    Rj = res(j);  m = Rj.sg >= -Rj.d + 1.5*Rj.sig;
    hl(j) = plot(Rj.sg(m), 100*Rj.Sec.e(m), '-', 'Color', cols{j}, 'LineWidth', 1.1);
    plot(Rj.sg(m), 100*Rj.Sec.e0(m), '--', 'Color', cols{j}, 'LineWidth', 0.9);
    emax = max([emax, 100*Rj.Sec.e(m), 100*Rj.Sec.e0(m)]);
end
yt = 10*ceil(1.3*emax/10);  plot([0 0], [0 yt], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5);  ylim([0 yt]);  box on;  styleAxes(a)
xlabel('s/\lambda_x');  ylabel('L_2 error of W (%)')
lg = legend(hl, arrayfun(@(j) sprintf('beam (%s), \\omega/N = %.1f', 'a' + j - 1, res(j).num.omega), 1:numel(res), 'UniformOutput', false), 'Location', 'northwest');
set(lg, 'FontSize', 8.5);  legend boxoff
text(0.05, 0.70, 'solid: focused beam', 'Units', 'normalized', 'FontSize', 8.5);  text(0.05, 0.62, 'dashed: tube beam', 'Units', 'normalized', 'FontSize', 8.5)
labs = {'(a)', '(b)', '(c)'};  xs = [0.005 0.385 0.625];
for i = 1:3, annotation('textbox', [xs(i) 0.9 0.05 0.08], 'String', labs{i}, 'LineStyle', 'none', 'FontSize', 10, 'FontName', 'Times'); end
saveFigure(h, P, 'MotherWavesCompact', 17.8, 6.0);
end
