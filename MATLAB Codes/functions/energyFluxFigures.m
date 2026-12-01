function [R, Q] = energyFluxFigures(P, C, fN, wR1, phM, FM, TH, SC, fid, Q)
%ENERGYFLUXFIGURES  figure FluxSection and the cut-off comparison (energy transfer to the secondary beams)
% Cut-off comparison (cutoffComparison.m; values written to the log, no figure): tube beams,
% simulations against the tube-beam theory up to the N and f cut-off frequencies.  The flux maps
% of sheet beams over (phi, theta2) (FM, TH of main.m, section [5]) are no longer a figure of the
% manuscript; their values are written to the log by section [5] of main.m.
% FluxSection: section theta2 = 20 deg of the sum-frequency fluxes (configuration B), Cauchy
% integral for f = 0 and f/N = 0.1 and the non-rotating vertical-velocity solution (SC of
% main.m, section [4]).
% Q (optional): theory curves of cutoffComparison.m from an earlier call, for a quick redraw.
% Compatible with MATLAB R2015a and Octave.
if nargin < 10, Q = []; end
% tube beams up to the cut-off frequencies: theory and simulations, written to the log
h = newFigure(17.5, 7.5);  set(h, 'Visible', 'off');
ax = [axes('Position', [0.08 0.30 0.40 0.60]), axes('Position', [0.58 0.30 0.40 0.60]), axes('Position', [0.08 0.0 0.90 0.14])];
[R, Q] = cutoffComparison(P, fN, C, fid, Q, ax);  close(h);
% FluxSection: section theta2 = 20 deg (configuration B)
h = newFigure(8.6, 6.6);
ax = axes('Position', [0.15 0.17 0.80 0.73]);  hold(ax, 'on');  hd = zeros(1, 4);  cl = {C.ws, C.wd};
for sd = 1:2
    hd(sd) = plot(ax, SC.phi, SC.F0(sd, :), '-', 'Color', cl{sd}, 'LineWidth', 1.4);
    hd(3) = plot(ax, SC.phi, SC.F1(sd, :), '--', 'Color', cl{sd}, 'LineWidth', 1.1);
    hd(4) = plot(ax, SC.phi(1:2:end), SC.Fv(sd, 1:2:end), 'o', 'Color', [0.15 0.15 0.15], 'MarkerSize', 3.5);
end
xlim(ax, [0 180]);  ylim(ax, [0 90]);  set(ax, 'XTick', 0:45:180);  box(ax, 'on');  styleAxes(ax)
xlabel(ax, '\phi (deg)');  ylabel(ax, 'F^\pm/(\alpha^2P_{\omega_1})')
legend(hd, {'F^+, f = 0', 'F^-, f = 0', 'f/N = 0.1', 'vertical velocity'}, 'Location', 'north', 'FontSize', 7.5);  legend(ax, 'boxoff')
saveFigure(h, P, 'FluxSection', 8.6, 6.6);
end
