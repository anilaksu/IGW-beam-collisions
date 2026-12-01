function R = cutoffSectionsFigure(runSum, runDif, P)
%CUTOFFSECTIONSFIGURE  secondary waves near the cut-off frequencies at the collision level (Fig. CutoffDNS)
% Horizontal (x-y) sections through the collision point of Re{W}/max|W| of the vertical velocity at
% the secondary frequency, without the sponge layers, (a, b) simulated and (c, d) from the steady
% theory (collisionFieldPlanes.m: forced and radiated field of the ideal tube beams of the nominal
% mother waves, switched on at their wave makers, with the rotation of the simulation):
% left, sum frequency omega_s = 0.97 N (runSum); right, difference frequency omega_d = 1.2 f (runDif).
% Each panel is normalized by its own maximum.  Returns, for each run, the ratio of the simulated to
% the theoretical maximum of |W| on the plane (R.amp), the correlation (R.corr) and the phase of
% sum W W_th^* (R.phase, deg).  Compatible with MATLAB R2015a and Octave.
if exist('OCTAVE_VERSION', 'builtin') && ~strcmp(graphics_toolkit(), 'qt')
    try, graphics_toolkit('qt'); catch, end
end
C = dnsColours();  runs = {runSum, runDif};  pm = [+1 -1];
W = 17.8;  H = 17.5;  h = newFigure(W, H);  colormap(C.rdbu);
hy = 0.355;  wb = hy*H/W;  x0 = [0.08, 0.08 + wb + 0.10];  y0 = [0.515 0.06];
R = struct('amp', [0 0], 'corr', [0 0], 'phase', [0 0]);
hdr = cell(1, 2);
for c = 1:2
    M = readRunMeta(runs{c});  b1 = M.beam(1);  b2 = M.beam(2);  xc = b1.xc;
    Wh = readHarmonic(M.dir, M, 'w', 2);
    L = M.Lx/2 - M.input.sponge_x;  X = M.x - xc(1);  Y = M.y - xc(2);  mx = abs(X) <= L;  my = abs(Y) <= L;
    w = interpZ(M, Wh, xc(3));  w = w(mx, my);
    S = collisionFieldPlanes(b1.k, b2.k, b1.amp, b2.amp, b1.sigma, 'gauss', pm(c), 0, L + 1.5, 3, 6, ...
                             [b1.distance b2.distance], M.f);
    [XX, YY] = ndgrid(X(mx), Y(my));
    wt = interp2(S.x, S.y, S.W(:, :, 1).', XX, YY, 'linear', 0);
    cc = sum(w(:).*conj(wt(:)))/sqrt(sum(abs(w(:)).^2)*sum(abs(wt(:)).^2));
    R.amp(c) = max(abs(w(:)))/max(abs(wt(:)));  R.corr(c) = abs(cc);  R.phase(c) = angle(cc)*180/pi;
    F = {w, wt};
    for r = 1:2
        a = axes('Position', [x0(c), y0(r), wb, hy]);  hold(a, 'on')
        q = F{r};  pcolor(X(mx), Y(my), real(q).'/max(abs(q(:))));  shading interp;  caxis([-1 1]);
        plot(0, 0, 'k+', 'MarkerSize', 7);
        axis equal;  xlim([-L L]);  ylim([-L L]);  box on;  styleAxes(a);
        set(a, 'Layer', 'top', 'XTick', -3:1:3, 'YTick', -3:1:3, 'TickDir', 'in');
        xlabel('(x-x_c)/\lambda_x');  ylabel('(y-y_c)/\lambda_x');
        lab = char('a' + (r - 1)*2 + c - 1);  src = {'simulation', 'theory'};
        title(sprintf('(%s) %s', lab, src{r}), 'FontSize', 9.5, 'FontWeight', 'normal');
    end
    sym = {'\omega_s = 0.97N', '\omega_d = 1.2f'};
    ks = b1.sigma*hypot(b1.k(1), b1.k(2))/pi;
    hdr{c} = {sprintf('%s:  \\omega_1/N = %.2f \\uparrow,  \\omega_2/N = %.2f \\downarrow,  \\phi = %.0f^\\circ', ...
               sym{c}, b1.omega, b2.omega, M.input.beam2_azimuth_deg), ...
              sprintf('Gaussian tube beams, \\kappa\\sigma = %.1f\\pi,  f/N = %.3g', ks, M.f)};
end
k = axes('Position', [0 0.915 1 0.08]);  axis(k, [0 1 0 1]);  axis(k, 'off');   % column headers
for c = 1:2
    text(x0(c) + wb/2, 0.5, hdr{c}, 'Parent', k, 'FontSize', 9, 'FontName', 'Times', 'HorizontalAlignment', 'center');
end
colourBar([x0(2) + wb + 0.015, y0(2), 0.012, y0(1) + hy - y0(2)], C.rdbu, [-1 1], [-1 0 1], 'Re\{W\}/max|W|');
saveFigure(h, P, 'CutoffDNS', W, H);
end
