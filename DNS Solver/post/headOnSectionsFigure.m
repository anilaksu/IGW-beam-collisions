function R = headOnSectionsFigure(runDir, P, DZ)
%HEADONSECTIONSFIGURE  horizontal sections of the sum-frequency field of the head-on collision
% Figure HeadOnSections: Re{W} of the vertical velocity at omega1 + omega2 on horizontal planes at
% the depths z_c - z = DZ below the collision point (default 0, 0.6, 1.2, 1.8, 2.4 lambda_x),
% (top row) simulation, interpolated in z, without the sponge layers, and (bottom row) theory, the
% solution of collisionFieldPlanes.m (forced response and radiated waves of the two tube beams,
% switched on at the wave makers of the simulation, with the amplitudes and phases A1, A2 of the
% simulated mother waves at the collision point).  Both rows of a column are normalized by the
% maximum of |W| of the simulation on that plane.  Markers: axes of the mother waves on the plane.
% Last panel: maximum of |W| on each plane against depth, normalized by the simulated maximum at
% the collision point, theory and simulation.  R.dnsLow (not drawn) is the simulated maximum after
% low-pass filtering (horizontal wavenumbers below 1.5 kappa), which removes the short waves of
% horizontal wavenumber 2 kappa radiated by the interaction of each mother wave with the weak,
% oppositely directed waves of the other wave maker.
% Returns the plane maxima R.dz, R.dns, R.dnsLow, R.theory, the amplitude factor R.fit, phase and
% correlation R.corr of the simulation against the theory at the collision point, and R.parasitic,
% the amplitudes of the oppositely directed components of the two mother waves relative to the beams.
% Compatible with MATLAB R2015a and Octave.
if nargin < 3, DZ = [0 0.6 1.2 1.8 2.4]; end
C = dnsColours();  M = readRunMeta(runDir);  b1 = M.beam(1);  b2 = M.beam(2);  xc = b1.xc;
[~, ix] = min(abs(M.x - xc(1)));  [~, iy] = min(abs(M.y - xc(2)));
kx = 2*pi/M.Lx*[0:ceil(M.Nx/2) - 1, -floor(M.Nx/2):-1].';  ky = 2*pi/M.Ly*[0:ceil(M.Ny/2) - 1, -floor(M.Ny/2):-1];
kh = hypot(b1.k(1), b1.k(2));  [~, ip] = min(abs(kx - kh));  [~, in] = min(abs(kx + kh));
A = [0 0];  R.parasitic = [0 0];  sg = [1 -1];
for i = 1:2                                            % amplitude at the collision point, oppositely directed part
    Q = readHarmonic(M.dir, M, 'w', i - 1);  q = interpZ(M, Q, xc(3));  A(i) = q(ix, iy);  F = fft2(q);
    R.parasitic(i) = max(abs(F(ternary(sg(i) > 0, in, ip), :)))/max(abs(F(ternary(sg(i) > 0, ip, in), :)));
end
A1 = A(1);  A2 = A(2);  clear Q
low = bsxfun(@plus, kx.^2, ky.^2) < (1.5*kh)^2;
W = readHarmonic(M.dir, M, 'w', 2);
L = M.Lx/2 - M.input.sponge_x;  X = M.x - xc(1);  Y = M.y - xc(2);  mx = abs(X) <= L;  my = abs(Y) <= L;
[XX, YY] = ndgrid(X(mx), Y(my));
dzc = 0:0.1:(xc(3) - min(M.z) - M.input.sponge_z);
S = collisionFieldPlanes(b1.k, b2.k, A1, A2, b1.sigma, b1.profile, +1, [-DZ, -dzc], 1.6*L, 4, 8, [b1.distance b2.distance]);
nd = numel(DZ);  R.dz = dzc;  R.dns = zeros(size(dzc));  R.theory = R.dns;  R.dnsLow = R.dns;
for j = 1:numel(dzc)
    w = interpZ(M, W, xc(3) - dzc(j));  R.dns(j) = max(max(abs(w(mx, my))));
    wl = ifft2(fft2(w).*low);  R.dnsLow(j) = max(max(abs(wl(mx, my))));
    R.theory(j) = max(max(abs(S.W(:, :, nd + j))));
end
h = newFigure(17.8, 7.2);  colormap(C.rdbu);  w0 = 0.12;  gap = 0.008;  x0 = 0.066;  hy = 0.30;  ys = [0.625 0.185];
cg1 = b1.cg/norm(b1.cg);  cg2 = b2.cg/norm(b2.cg);  D0 = max(max(abs(interpZ(M, W, xc(3)))));
for j = 1:nd
    w = interpZ(M, W, xc(3) - DZ(j));  w = w(mx, my);  Am = max(abs(w(:)));
    wt = interp2(S.y, S.x, real(S.W(:, :, j)), YY, XX) + 1i*interp2(S.y, S.x, imag(S.W(:, :, j)), YY, XX);
    if j == 1
        R.fit = sum(conj(wt(:)).*w(:))/sum(abs(wt(:)).^2);
        R.corr = abs(sum(conj(wt(:)).*w(:)))/(norm(wt(:))*norm(w(:)));
    end
    F = {w, wt};
    for r = 1:2
        a = axes('Position', [x0 + (j - 1)*(w0 + gap), ys(r), w0, hy]);  hold on
        pcolor(X(mx), Y(my), real(F{r}).'/Am);  shading interp;  caxis([-1 1]);
        cg = {cg1, cg2};  cl = {C.blue, C.red};  ds = [b1.distance b2.distance];
        for i = 1:2                                    % axis of the mother wave on the plane
            s = -DZ(j)/cg{i}(3);  p = s*cg{i};
            if s > -ds(i) && abs(p(1)) < L && abs(p(2)) < L
                plot(p(1), p(2), 'o', 'Color', cl{i}, 'MarkerFaceColor', cl{i}, 'MarkerSize', 3.5);
            end
        end
        plot(0, 0, 'k+', 'MarkerSize', 5);
        axis equal;  xlim([-L L]);  ylim([-L L]);  box on;  styleAxes(a);  tk = 2*floor(L/2);
        set(a, 'XTick', -tk:tk:tk, 'YTick', -tk:tk:tk, 'Layer', 'top', 'TickDir', 'out');
        if r == 2, xlabel('(x-x_c)/\lambda_x'); else, set(a, 'XTickLabel', []); end
        if j == 1, ylabel('(y-y_c)/\lambda_x'); else, set(a, 'YTickLabel', []); end
        lt = char('a' + (r - 1)*nd + j - 1);
        text(0, 1.2*L, sprintf('(%s) z_c-z = %.1f', lt, DZ(j)), 'FontSize', 8, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
        if r == 1, text(0.95*L, 0.80*L, sprintf('\\times%.2f', Am/D0), 'FontSize', 7.5, 'HorizontalAlignment', 'right'); end
        if j == 1
            text(-0.92*L, 0.80*L, ternary(r == 1, 'DNS', 'theory'), 'FontSize', 8.5, 'FontWeight', 'bold');
            quiver(-0.92*L, -0.80*L, 0.45*L, 0, 'AutoScale', 'off', 'Color', C.blue, 'LineWidth', 1.2, 'MaxHeadSize', 0.4);
            quiver(0.92*L, -0.80*L, -0.45*L, 0, 'AutoScale', 'off', 'Color', C.red, 'LineWidth', 1.2, 'MaxHeadSize', 0.4);
            text(-0.92*L, -0.58*L, '\omega_1', 'Color', C.blue, 'FontSize', 8);  text(0.62*L, -0.58*L, '\omega_2', 'Color', C.red, 'FontSize', 8);
        end
    end
end
colourBar([x0 + nd*(w0 + gap) - gap + 0.004, ys(2), 0.009, ys(1) + hy - ys(2)], C.rdbu, [-1 1], [-1 0 1], '');
a = axes('Position', [x0 + nd*(w0 + gap) + 0.125, ys(2), 0.15, ys(1) + hy - ys(2) - 0.03]);  hold on
semilogy(R.dz, R.theory/D0, '-', 'Color', C.blue, 'LineWidth', 1.3);
semilogy(R.dz(1:3:end), R.dns(1:3:end)/D0, 'o', 'Color', [0.15 0.15 0.15], 'MarkerSize', 3.5);
set(a, 'YScale', 'log', 'XTick', 0:1:3);  ylim([1e-3 2]);  xlim([0 max(R.dz)]);  box on;  styleAxes(a)
xlabel('(z_c-z)/\lambda_x');  ylabel('max|W| / max|W_{DNS}(z_c)|');
title(sprintf('(%s)', char('a' + 2*nd)), 'FontSize', 8.5, 'FontWeight', 'normal');
legend({'theory', 'DNS'}, 'Location', 'southwest', 'FontSize', 7);  legend(a, 'boxoff')
saveFigure(h, P, 'HeadOnSections', 17.8, 7.2);
fprintf('    head-on sections: DNS/theory at z_c %.3f (phase %.1f deg), correlation %.3f; oppositely directed mother waves %.2f%%, %.2f%%\n', ...
        abs(R.fit), angle(R.fit)*180/pi, R.corr, 100*R.parasitic);
end
