function R = secondaryEvolutionFigure(runs, P)
%SECONDARYEVOLUTIONFIGURE  growth of the secondary wave near the N cut-off (Fig. SecondaryEvolution)
% runs: time-resolved simulations (segment_omega output of the solver, seg_w_<k>.c64: complex
% amplitude Q at omega_s in the Hann window k, q = Re{Q exp(-i omega_s t)}), Gaussian tube beams.
% Energy measure E = int |Q|^2 dV of the secondary wave in the interior box |x - x_c|, |y - y_c| <= 3.5,
% |z - z_c| <= 2.4 lambda_x against time, normalized by (A_1 A_2)^2 (nominal amplitudes of the mother
% waves): simulations (symbols), the steady solution of the same Gaussian tube beams
% (collisionFieldPlanes.m, dashed lines at its energy in the same box).  The comparison with the
% resonant growth E ~ t - t0 of Akylas & Karimi (2012), through the simulated energy 50 N^-1 after the
% switch-on t0, is computed but not drawn (R.Eak, written to the log by dnsPostWide.m).
% Returns R.t{i}, R.E{i} (simulation, normalized), R.Es(i) (steady, normalized), R.Eak(i) (anchor of the
% growth law) and R.dEdt{i}, R.tr{i}, R.rate(i) (growth rate of the simulations, mean over the last 40%).
% Compatible with MATLAB R2015a and Octave.
t0 = 50;  box3 = [3.5 2.4];  nr = numel(runs);
R = struct();  R.t = cell(1, nr);  R.E = R.t;  R.dEdt = R.t;  R.tr = R.t;  R.Es = zeros(1, nr);  R.rate = R.Es;
for i = 1:nr
    M = readRunMeta(runs{i});  b1 = M.beam(1);  b2 = M.beam(2);  xc = b1.xc;  sc = (b1.amp*b2.amp)^2;
    X = M.x - xc(1);  Y = M.y - xc(2);  Z = M.z - xc(3);
    mx = abs(X) <= box3(1);  my = abs(Y) <= box3(1);  mz = abs(Z) <= box3(2);  wz = M.wz(mz);
    sg = load(fullfile(M.dir, 'segments.txt'));  tc = (sg(:, 2) + sg(:, 3))/2;  E = zeros(size(tc));
    for j = 1:numel(tc)
        f = fopen(sprintf('%s/seg_w_%03d.c64', M.dir, sg(j, 1)));  a = fread(f, inf, 'single');  fclose(f);
        Q = reshape(complex(a(1:2:end), a(2:2:end)), M.Nx, M.Ny, M.Nz + 1);  Q = Q(mx, my, mz);
        E(j) = reshape(sum(sum(abs(Q).^2, 1), 2), 1, [])*wz*M.dA;
    end
    % steady solution of the same tube beams, energy in the same box
    zs = -box3(2):0.05:box3(2);
    S = collisionFieldPlanes(b1.k, b2.k, b1.amp, b2.amp, b1.sigma, 'gauss', +1, zs, 5, 3, 6, [b1.distance b2.distance]);
    m = abs(S.x) <= box3(1);  Ws = S.W(m, m, :);  dx = S.x(2) - S.x(1);
    R.Es(i) = sum(abs(Ws(:)).^2)*dx^2*(zs(2) - zs(1))/sc;
    R.t{i} = tc;  R.E{i} = E/sc;  R.om(i) = M.input.segment_omega;
    d = (R.E{i}(3:end) - R.E{i}(1:end - 2))./(tc(3:end) - tc(1:end - 2));  d = conv(d, [1 1 1]/3, 'same');
    R.tr{i} = tc(2:end - 1);  R.dEdt{i} = d;
    late = R.tr{i} >= R.tr{i}(end) - 0.4*(R.tr{i}(end) - t0);  R.rate(i) = mean(d(late));
end
% ---------------- figure
if exist('OCTAVE_VERSION', 'builtin') && ~strcmp(graphics_toolkit(), 'qt')
    try, graphics_toolkit('qt'); catch, end                 % sharper lines and markers than gnuplot
end
W = 8.6;  H = 8.0;  h = newFigure(W, H);
cs = [0.80 0.16 0.16; 0.13 0.30 0.70];  mk = {'o', 's'};  gl = [0.90 0.90 0.90];  ak = [0.35 0.35 0.35];
sE = 1e5;  tmax = max(cellfun(@max, R.t));  ta = t0 + 50;          % plotting scale of E; anchor of the growth law
a = axes('Position', [0.15 0.13 0.81 0.58]);  hold(a, 'on');
ymax = 1.15*max(cellfun(@max, R.E))/sE;
for y = 0.5:0.5:ymax, plot(a, [0 tmax], [y y], '-', 'Color', gl, 'LineWidth', 0.5); end
plot(a, [t0 t0], [0 ymax], ':', 'Color', ak, 'LineWidth', 1);
text(t0 + 6, 0.95*ymax, 't_0', 'Parent', a, 'FontSize', 9, 'Color', ak, 'FontName', 'Times');
R.Eak = zeros(1, nr);
for i = 1:nr
    plot(a, [0 tmax], R.Es(i)*[1 1]/sE, '--', 'Color', cs(i, :), 'LineWidth', 1.5);
    R.Eak(i) = interp1(R.t{i}, R.E{i}, ta);                      % anchor of the resonant growth E ~ t - t0 (not drawn)
    plot(a, R.t{i}(1:2:end), R.E{i}(1:2:end)/sE, mk{i}, 'Color', cs(i, :), 'MarkerFaceColor', 'w', 'MarkerSize', 4.5, 'LineWidth', 1.0);
end
xlim(a, [0 tmax]);  ylim(a, [0 ymax]);  box(a, 'on');  styleAxes(a);  set(a, 'Layer', 'top', 'LineWidth', 0.8)
xlabel(a, 'Nt');  ylabel(a, 'E / (A_1A_2)^2   (\times10^5)');
% key above the axes (drawn by hand: identical in MATLAB and Octave)
k = axes('Position', [0.02 0.74 0.96 0.25]);  hold(k, 'on');  axis(k, [0 1 0 1]);  axis(k, 'off');
nm = arrayfun(@(w) sprintf('\\omega_s = %.2fN', w), R.om, 'UniformOutput', false);
for i = 1:nr
    text(0.64 + (i - 1)*0.22, 0.92, nm{i}, 'Parent', k, 'FontSize', 9, 'FontName', 'Times', 'Color', cs(i, :), 'HorizontalAlignment', 'center');
end
rows = {'simulation', 'steady solution'};  yr = [0.58 0.24];
for q = 1:2
    text(0.0, yr(q), rows{q}, 'Parent', k, 'FontSize', 8.5, 'FontName', 'Times');
    for i = 1:nr
        x0 = 0.64 + (i - 1)*0.22 - 0.045;
        switch q
            case 1, plot(k, x0 + 0.045, yr(q), mk{i}, 'Color', cs(i, :), 'MarkerFaceColor', 'w', 'MarkerSize', 4.5, 'LineWidth', 1.0);
            case 2, plot(k, x0 + [0 0.09], [yr(q) yr(q)], '--', 'Color', cs(i, :), 'LineWidth', 1.5);
        end
    end
end
saveFigure(h, P, 'SecondaryEvolution', W, H);
end
