function conicalWavesFigure(ksC, Ftot, Sc, nm, C, P)
%CONICALWAVESFIGURE  energy flux of the conical secondary waves against the beam width (Fig. ConicalWaves)
% Radiated flux F/(alpha^2 P_omega1) of the four conical waves (Ftot(c, :), names nm{c}) against
% kappa sigma (ksC) for Gaussian tube beams: head-on sum-frequency waves, downward and upward
% (violet, solid and dashed), and co-directional difference-frequency waves, upward for a downward
% omega2 beam and downward for an upward one (orange, solid and dashed); triangles: upper bounds of
% the head-on simulation with kappa sigma = 2 pi (Sc([1 3])).  Compatible with MATLAB R2015a and Octave.
W = 8.6;  H = 9.0;  h = newFigure(W, H);
cs = {C.ws, C.ws, C.wd, C.wd};  ls = {'-', '--', '-', '--'};
a = axes('Position', [0.17 0.12 0.78 0.56]);  hold(a, 'on');
for c = 1:4, plot(a, ksC/pi, log10(Ftot(c, :)), ls{c}, 'Color', cs{c}, 'LineWidth', 1.6); end
plot(a, [2 2], log10(Sc([1 3])), 'v', 'Color', 'k', 'MarkerSize', 5, 'LineWidth', 0.9);
xlim(a, [0.5 4]);  ylim(a, [-30 5]);  set(a, 'YTick', -30:10:0, 'YTickLabel', {'10^{-30}', '10^{-20}', '10^{-10}', '1'});
box(a, 'on');  styleAxes(a);  xlabel(a, '\kappa\sigma/\pi');  ylabel(a, 'F/(\alpha^2P_{\omega_1})');
k = axes('Position', [0.04 0.71 0.94 0.28]);  hold(k, 'on');  axis(k, [0 1 0 1]);  axis(k, 'off');   % key drawn by hand
for c = 1:4
    y = 0.9 - 0.19*(c - 1);
    plot(k, [0.02 0.14], [y y], ls{c}, 'Color', cs{c}, 'LineWidth', 1.6);
    text(0.17, y, nm{c}, 'Parent', k, 'FontSize', 8, 'FontName', 'Times');
end
plot(k, 0.08, 0.14, 'v', 'Color', 'k', 'MarkerSize', 5, 'LineWidth', 0.9);
text(0.17, 0.14, 'simulation, upper bounds (\kappa\sigma = 2\pi)', 'Parent', k, 'FontSize', 8, 'FontName', 'Times');
saveFigure(h, P, 'ConicalWaves', W, H);
end
