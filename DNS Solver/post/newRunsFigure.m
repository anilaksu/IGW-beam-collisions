%% newRunsFigure.m  --  Fig_NewRuns: further collisions, simulations against the theory
% Reads new_runs.mat (newRunsAnalysis.m).  Energy flux of the secondary beams of the further
% collisions of section V F, grouped by the property tested: (1, 2) configuration A at
% phi = 60 deg, kappa sigma = 2.5 pi, focused wave makers; (3, 4) k_z1 + k_z2 = 0;
% (5, 6) k_z1 = k_z2, both mother waves from below; (7, 8) omega_s = 0.97 N;
% (9) omega_d = 1.2 f, f/N = 0.1.  Compatible with MATLAB R2015a and Octave.
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
addpath(here);  addpath(fullfile(here, '..', '..', 'MATLAB Codes', 'functions'));
figDir = fullfile(here, '..', '..', 'figs');
load(fullfile(here, 'new_runs.mat'));
P = struct('figDir', figDir, 'png', false);  Cc = figureColours();
lab = {'\omega_s down', '\omega_d up', '\omega_s down', '\omega_s up', ...
       '\phi = 30^\circ', '\phi = 90^\circ', '\omega_s down', '\omega_s up', '\omega_d up'};
grp = {[1 2], 'negligible dispersion'; [3 4], 'k_{z1}+k_{z2}=0'; [5 6], 'k_{z1}=k_{z2}'; [7 8], '\omega_s=0.97N'; 9, '\omega_d=1.2f'};
shade = [0.93 0.95 0.99; 0.96 0.96 0.96];
h = newFigure(17, 6.5);
ax = axes('Parent', h, 'Position', [0.08 0.13 0.90 0.78]);  hold(ax, 'on');
ylo = 1e-1;  yhi = 1e6;
for g = 1:size(grp, 1)               % background bands and group titles
    xs = grp{g, 1};
    patch([min(xs) - 0.5, max(xs) + 0.5, max(xs) + 0.5, min(xs) - 0.5], [ylo ylo yhi yhi], shade(mod(g, 2) + 1, :), ...
          'EdgeColor', 'none', 'Parent', ax);
    text(mean(xs), 2.2e6, grp{g, 2}, 'HorizontalAlignment', 'center', 'FontSize', 8.5, 'Parent', ax);
end
ok = find(~isnan(tab(:, 3))).';
for i = ok
    d = D{i};  x = tab(i, 1);
    th3 = max([d.th.ideal, d.th.disp, d.th.measured], ylo);
    plot(ax, [x - 0.28 x + 0.28], th3(1)*[1 1], '-', 'Color', Cc.wd, 'LineWidth', 2.2);          % ideal tubes
    plot(ax, x - 0.14, th3(2), 'v', 'Color', Cc.ws, 'MarkerFaceColor', Cc.ws, 'MarkerSize', 4.5);  % dispersed beams
    plot(ax, x + 0.14, th3(3), 'd', 'Color', Cc.w1, 'MarkerFaceColor', 'w', 'MarkerSize', 4.5, 'LineWidth', 0.9);
    if d.th.ideal < 1e-3
        text(x, 0.17, sprintf('theory 10^{%d}', round(log10(d.th.ideal))), 'FontSize', 7.5, 'HorizontalAlignment', 'center', 'Parent', ax);
        plot(ax, x, max(d.Fn(end), ylo), 'v', 'Color', 'k', 'MarkerSize', 6, 'LineWidth', 1.1);
    else
        plot(ax, [x x], [min(d.Fn) max(d.Fn)], '-', 'Color', 'k', 'LineWidth', 1.0);
        plot(ax, x, d.Fn_mean, 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
    end
end
labN = arrayfun(@(i) sprintf('%d: %s', i, lab{i}), 1:9, 'UniformOutput', false);
set(ax, 'YScale', 'log', 'XTick', 1:9, 'XTickLabel', labN, 'XLim', [0.5 9.5], 'YLim', [ylo yhi], 'YTick', 10.^(-1:6), 'Layer', 'top');
if ~exist('OCTAVE_VERSION', 'builtin'), set(ax, 'XTickLabelRotation', 30); end
ylabel(ax, 'F/(\alpha^2P_{\omega_1})');  box(ax, 'on');  styleAxes(ax);
hh = [plot(ax, NaN, NaN, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5), plot(ax, NaN, NaN, '-', 'Color', Cc.wd, 'LineWidth', 2.2), ...
      plot(ax, NaN, NaN, 'v', 'Color', Cc.ws, 'MarkerFaceColor', Cc.ws), plot(ax, NaN, NaN, 'd', 'Color', Cc.w1, 'LineWidth', 0.9), ...
      plot(ax, NaN, NaN, 'kv', 'MarkerSize', 6)];
lg = legend(hh, {'simulation (range over the surfaces)', 'theory, ideal tubes', 'theory, dispersed beams', 'theory, measured beams', 'simulation, no beam (upper bound)'}, ...
            'Location', 'southwest', 'FontSize', 8);  legend(ax, 'boxoff');
saveFigure(h, P, 'NewRuns', 17, 6.5);
