function [R, Q] = cutoffComparison(P, fN, C, fid, Q, ax)
%CUTOFFCOMPARISON  steady theory and simulations of tube beams up to the N and f cut-off frequencies
% Not a figure of the manuscript, which quotes the values written to the log; drawn into the axes
% ax = [sum, difference, key], or without ax a stand-alone figure CutoffComparison: energy flux F/(alpha^2 P_omega1)
% of the secondary beam (alpha: amplitude of the mother beams, P_omega1: flux of the omega_1 beam of
% unit amplitude) against the secondary frequency; abscissa log10[(omega - f)/(N - omega)],
% labelled by omega/N; difference frequencies are plotted at omega/N = (omega_d/f) fN, since the
% response near the f cut-off is set by omega_d/f.
%  filled symbols: simulations; open symbols: tube-beam theory (ideal tubes of the nominal mother
%      waves) for the same collisions;
%  (d) omega_1 + omega_2: configurations A and B (kappa sigma = 2 pi, focused) and cases 1, 3, 4, 7;
%      lines: downward sum-frequency beam of configuration B (theta1 = 35 deg, phi = 30 deg) as
%      theta2 increases (solid) and geometry of case 7 (kappa sigma = 1.5 pi) as omega_2 increases (dashed);
%  (e) omega_1 - omega_2: upward and downward difference-frequency beams (kappa sigma = 2 pi) and
%      cases 2, 9; lines: upward beam of omega_1 = sin 35, omega_2 = sin 14 at phi = 150 deg as f
%      increases (solid) and geometry of case 9 (omega_1 = 0.7 N, omega_2 = 0.58 N, phi = 20 deg,
%      kappa sigma = 1.5 pi) as f increases at fixed omega_d (dashed).
% Shading: frequencies not reached by the simulations (omega_s > 0.97 N, omega_d < 1.5 f); red lines:
% omega_s = 0.97 N and omega_d = 17 f.
% The sheet-beam curves (Fd, Fu) and the normalized tube curves are still computed and logged.
% Simulations: P.dnsDir tables (kappa sigma = 2 pi collisions: dns_main_sum, dns_ref_sum,
% dns_dif_* and dns_ray_*; further collisions: dns_new_runs).  Only collisions whose theory
% radiates a beam and whose simulated beam is resolved are shown; all fluxes extrapolated to
% the collision point.  R: [x, F_DNS/F_th, group, F_DNS, F_th]; Q: the theory curves (fields ws, Fd,
% Fu, Ft, xd, Td and the sweeps w2v, F7, xdU, FU, xd9, F9), which may be passed back as the fifth
% argument to redraw the figure quickly.
% Compatible with MATLAB R2015a and Octave.
if nargin < 4, fid = 1; end
wsMax = 0.97;  xdMin = 17;  kap = 2*pi;
Gz = @(w, f) (w.^2 - f.^2).^1.5.*sqrt(1 - w.^2)./(w.*(1 - f.^2));
kzOf = @(w, f, s) s*kap*sqrt((1 - w^2)/(w^2 - f^2));
nrm = @(F, x, x0) F/interp1(x, F, x0);
% ---------------- (a) N cut-off, steady theory
if nargin < 5 || isempty(Q)
w1 = sin(35*pi/180);  th2 = [linspace(15, 24, 19), linspace(24.1, 25.4, 14)];
th2 = th2(w1 + sin(th2*pi/180) < 0.999);  ws = w1 + sin(th2*pi/180);
Fd = nan(size(ws));  Fu = Fd;  Ft = Fd;
for i = 1:numel(th2)
    w2 = sin(th2(i)*pi/180);
    v = cauchyFlux(w1, w2, fN, 178*pi/180, -1, +1, -1);  if ~isempty(v), Fd(i) = v(1); end
    v = cauchyFlux(w1, w2, fN, 5*pi/180, -1, +1, +1);    if ~isempty(v), Fu(i) = v(1); end
    k1 = [kap 0 kzOf(w1, fN, -1)];  k2 = [kap*cos(pi/6) kap*sin(pi/6) kzOf(w2, fN, +1)];
    cs = sqrt((1 - ws(i)^2)/(ws(i)^2 - fN^2));  res = min(24, max(8, ceil(1.6*cs)));
    Rt = profileSecondaryRot(k1, k2, 1, equalFluxAmplitude(w1, w2, 1), 1, 'gauss', +1, fN, res, 400);
    Ft(i) = Rt.dn;
end
% ---------------- (c) f cut-off, steady theory (omega_d fixed, f increased)
v1 = 0.7;  v2 = 0.58;  wd = v1 - v2;
xd = [30 25 20 17 14 11 8 6 5 4 3.5 3 2.5 2.2 2 1.8 1.6 1.5 1.4 1.3 1.25 1.2];
Sd = nan(size(xd));  Td = Sd;
for i = 1:numel(xd)
    f = wd/xd(i);
    k1 = [kap 0 kzOf(v1, f, -1)];  k2 = [kap*cos(pi/9) kap*sin(pi/9) kzOf(v2, f, +1)];
    cs = sqrt((1 - wd^2)/(wd^2 - f^2));  res = min(24, max(8, ceil(1.6*cs)));
    Rt = profileSecondaryRot(k1, k2, 1, equalFluxAmplitude(v1, v2, 1), 1, 'gauss', -1, f, res, 400);
    Td(i) = Rt.up/beamFlux(k1, v1, f);
end
Q = struct('ws', ws, 'Fd', Fd, 'Fu', Fu, 'Ft', Ft, 'xd', xd, 'Td', Td);
end
% ---------------- theory sweeps through simulated collisions (energy flux F/(alpha^2 P_omega1))
if ~isfield(Q, 'F7')
    rs = @(om, f) min(24, max(8, ceil(1.6*sqrt((1 - om^2)/(om^2 - f^2)))));
    sg = 0.75;                                                     % kappa sigma = 1.5 pi (cases 7 and 9)
    % case 7: omega1 = 0.55 N (up), omega2 (down) increased, phi = 90 deg, downward sum-frequency beam
    v1 = 0.55;  Q.w2v = [0.25 0.30 0.34 0.37 0.39 0.40 0.41 0.42 0.425 0.43 0.435 0.44 0.445 0.448];  Q.F7 = nan(size(Q.w2v));
    for i = 1:numel(Q.w2v)
        v2 = Q.w2v(i);  k1 = [kap 0 kzOf(v1, fN, -1)];  k2 = [0 kap kzOf(v2, fN, +1)];
        Rt = profileSecondaryRot(k1, k2, 1, equalFluxAmplitude(v1, v2, 1), sg, 'gauss', +1, fN, rs(v1 + v2, fN), 400);
        Q.F7(i) = Rt.dn/(beamFlux(k1, v1, fN)*sg^2);
    end
    % upward difference-frequency beam of configuration U at phi = 150 deg (kappa sigma = 2 pi), f increased at fixed omega_d
    v1 = sin(35*pi/180);  v2 = sin(14*pi/180);  wdU = v1 - v2;
    Q.xdU = [40 30 27.64 20 14 10 7 5 4 3 2.5 2 1.6 1.4 1.2];  Q.FU = nan(size(Q.xdU));
    for i = 1:numel(Q.xdU)
        f = wdU/Q.xdU(i);  k1 = [kap 0 kzOf(v1, f, -1)];  k2 = [kap*cos(5*pi/6) kap*sin(5*pi/6) kzOf(v2, f, +1)];
        Rt = profileSecondaryRot(k1, k2, 1, equalFluxAmplitude(v1, v2, 1), 1, 'gauss', -1, f, rs(wdU, f), 400);
        Q.FU(i) = Rt.up/beamFlux(k1, v1, f);
    end
    % case 9: omega1 = 0.7 N (up), omega2 = 0.58 N (down), phi = 20 deg, upward difference-frequency beam, f increased
    v1 = 0.7;  v2 = 0.58;  wd9 = v1 - v2;  Q.xd9 = [30 20 17 11 8 5 4 3 2.5 2 1.6 1.4 1.3 1.2];  Q.F9 = nan(size(Q.xd9));
    for i = 1:numel(Q.xd9)
        f = wd9/Q.xd9(i);  k1 = [kap 0 kzOf(v1, f, -1)];  k2 = [kap*cos(pi/9) kap*sin(pi/9) kzOf(v2, f, +1)];
        Rt = profileSecondaryRot(k1, k2, 1, equalFluxAmplitude(v1, v2, 1), sg, 'gauss', -1, f, rs(wd9, f), 400);
        Q.F9(i) = Rt.up/(beamFlux(k1, v1, f)*sg^2);
    end
end
ws = Q.ws;  Fd = Q.Fd;  Fu = Q.Fu;  Ft = Q.Ft;  xd = Q.xd;  Td = Q.Td;  w1 = sin(35*pi/180);  wd = 0.7 - 0.58;
% ---------------- simulations: ratio to the ideal-tube theory
D = P.dnsDir;  R = zeros(0, 5);                                    % [x, F_DNS/F_th, group, F_DNS, F_th]
A = readData(fullfile(D, 'dns_main_sum.txt'));  TA = readData(fullfile(D, 'theory_main_sum.txt'));
RA = readData(fullfile(D, 'dns_ray_sum_A.txt'));
for i = 1:size(A, 1)
    if A(i, 3) < 0.5*A(i, 4), continue; end                           % no radiated beam (flux decays)
    zm = 1.8;  if A(i, 1) > 90, zm = 2.4; end
    rate = RA(find(RA(:, 1) == A(i, 1), 1), 4);
    Fs = A(i, 2)*exp(rate*zm/0.8);  Ft0 = interp1(TA(:, 1), TA(:, 2), A(i, 1));
    R = [R; 0.8, Fs/Ft0, 1, Fs, Ft0]; %#ok<AGROW>
end
B = readData(fullfile(D, 'dns_ref_sum.txt'));  TB = readData(fullfile(D, 'theory_sum_dn_th20.txt'));
RB = readData(fullfile(D, 'dns_ray_sum_B.txt'));  wsB = w1 + sin(20*pi/180);
for i = 1:size(B, 1)
    if B(i, 3) < 0.5*B(i, 4), continue; end
    rate = RB(find(RB(:, 1) == B(i, 1), 1), 4);
    Fs = B(i, 2)*exp(rate*2.4/wsB);  Ft0 = interp1(TB(:, 1), TB(:, 2), B(i, 1));
    R = [R; wsB, Fs/Ft0, 2, Fs, Ft0]; %#ok<AGROW>
end
fam = {'dns_dif_up_th14.txt', 'theory_dif_up_th14.txt', w1 - sin(14*pi/180);  'dns_dif_dn_th11.txt', 'theory_dif_dn_th11.txt', w1 - sin(11*pi/180)};
for q = 1:2
    S = readData(fullfile(D, fam{q, 1}));  T = readData(fullfile(D, fam{q, 2}));
    for i = 1:size(S, 1)
        Fth = interp1(T(:, 1), T(:, 2), S(i, 1));
        if Fth < 10, continue; end                                       % weak beam at the detection limit
        R = [R; fam{q, 3}/fN, S(i, 2)/Fth, 3 + q - 1, S(i, 2), Fth]; %#ok<AGROW>
    end
end
N9 = readData(fullfile(D, 'dns_new_runs.txt'));                          % cases 1-9 (subsection V F)
use = [1 2 3 4 7 9];  fCase = [fN fN fN fN fN 0.1];
for j = 1:numel(use)
    r = N9(N9(:, 1) == use(j), :);  om = r(2);  rat = r(4)/r(5);
    if om > 0.5, R = [R; om, rat, 5, r(4), r(5)]; else, R = [R; om/fCase(j), rat, 6, r(4), r(5)]; end %#ok<AGROW>
end
% ---------------- panels: energy flux F/(alpha^2 P_omega1) of theory and simulations
% abscissa: logit of (omega - f)/(N - f), labelled by omega/N (f/N = fN); ax(1): sum frequency
% (towards N), ax(2): difference frequency (towards f), ax(3): key of the symbols.  Lines: theory
% swept in frequency through a simulated collision (solid: kappa sigma = 2 pi, dashed: 1.5 pi);
% filled symbols: simulations; open symbols: theory for the same collisions
if nargin < 6 || isempty(ax)                                      % stand-alone figure
    h = newFigure(17.5, 7.5);
    ax = [axes('Position', [0.08 0.30 0.40 0.60]), axes('Position', [0.58 0.30 0.40 0.60]), axes('Position', [0.08 0.0 0.90 0.14])];
    pre = {'(a) ', '(b) '};
else
    h = [];  pre = {'(d) ', '(e) '};
end
T = @(w) log10((w - fN)./(1 - w));
mk = {'o', 's', '^', 'v', 'd', 'd'};  col = {C.w1, C.w2, C.ws, C.wd, [0.15 0.15 0.15], [0.15 0.15 0.15]};
gr = [0.88 0.88 0.88];  red = [0.8 0.1 0.1];  kc = [0.1 0.1 0.1];
xs = R(:, 1);  dif = ismember(R(:, 3), [3 4 6]);  xs(dif) = xs(dif)*fN;      % difference frequencies: omega_d/f -> omega/N
w1B = sin(35*pi/180);  kB = [kap 0 kzOf(w1B, fN, -1)];
cur = {T(ws), Ft/beamFlux(kB, w1B, fN), T(Q.w2v + 0.55), Q.F7; T(Q.xdU*fN), Q.FU, T(Q.xd9*fN), Q.F9};
lab = {'configuration B, \phi = 30^\circ', 'case 7', '\omega_1-\omega_2 upward, \phi = 150^\circ', 'case 9'};
lpos = [0.56 0.86; 0.62 0.73; 0.42 0.88; 0.30 0.43];              % curve labels (normalized axes units)
xls = T([0.7 0.999]);  xld = T([1.1*fN 0.55]);
tvs = [0.7 0.8 0.9 0.95 0.97 0.99];  tls = {'0.7', '0.8', '0.9', '0.95', '0.97', '0.99'};
tvd = [1.2*fN 1.5*fN 2*fN 0.05 0.1 0.2 0.4];  tld = {'1.2f', '1.5f', '2f', '0.05', '0.1', '0.2', '0.4'};
pan = {'\omega_1+\omega_2: simulations and tube-beam theory', '\omega_1-\omega_2: simulations and tube-beam theory'};
grp = {[1 2 5], [3 4 6]};
for p = 1:2
    a = ax(p);  axes(a);  hold(a, 'on');  issum = p == 1;
    if issum, xl = xls; else, xl = xld; end
    sel = ismember(R(:, 3), grp{p});  vals = [R(sel, 4); R(sel, 5)];
    cv = [cur{p, 2}(:); cur{p, 4}(:)];  cv = cv(isfinite(cv) & cv > 0.01*min(vals) & cv < 100*max(vals));  vals = [vals; cv];
    yl = 10.^[floor(log10(min(vals))) - 0.3, ceil(log10(max(vals))) + 0.6];
    if issum, patch([T(wsMax) xl(2) xl(2) T(wsMax)], yl([1 1 2 2]), gr, 'EdgeColor', 'none', 'Parent', a);
    else, patch([xl(1) T(1.5*fN) T(1.5*fN) xl(1)], yl([1 1 2 2]), gr, 'EdgeColor', 'none', 'Parent', a); end
    for q = 1:2
        cy = cur{p, 2*q};  cy(~isfinite(cy)) = NaN;  ls = '-';  if q == 2, ls = '--'; end
        plot(a, cur{p, 2*q - 1}, cy, ls, 'Color', kc, 'LineWidth', 1.3);
    end
    if issum, plot(a, T(wsMax)*[1 1], yl, '-', 'Color', red, 'LineWidth', 1.3);
    else, plot(a, T(xdMin*fN)*[1 1], yl, '-', 'Color', red, 'LineWidth', 1.3); end
    for g = grp{p}
        s = R(:, 3) == g;
        plot(a, T(xs(s)), R(s, 5), mk{g}, 'Color', col{g}, 'MarkerFaceColor', 'w', 'MarkerSize', 7, 'LineWidth', 1.0);
        plot(a, T(xs(s)), R(s, 4), mk{g}, 'Color', col{g}, 'MarkerFaceColor', col{g}, 'MarkerSize', 4.5);
    end
    if issum, set(a, 'XTick', T(tvs), 'XTickLabel', tls); else, set(a, 'XTick', T(tvd), 'XTickLabel', tld); end
    set(a, 'YScale', 'log');
    xlim(a, xl);  ylim(a, yl);  box(a, 'on');  styleAxes(a)
    if issum, xlabel(a, '\omega_s/N'); else, xlabel(a, '\omega_d/N  (f/N = 0.012)'); end
    ylabel(a, 'F/(\alpha^2P_{\omega_1})');  title(a, [pre{p} pan{p}], 'FontWeight', 'normal', 'FontSize', 9.5)
    for q = 1:2                                                    % single-line labels (Octave drops multi-line strings in PDF)
        r = 2*(p - 1) + q;  tx = xl(1) + lpos(r, 1)*diff(xl);  ty = 10^(log10(yl(1)) + lpos(r, 2)*diff(log10(yl)));
        text(tx, ty, lab{r}, 'Parent', a, 'FontSize', 8, 'HorizontalAlignment', 'left');
    end
end
% key of the symbols and lines
lx = ax(3);  axes(lx);  hold(lx, 'on');  axis(lx, [0 1 0 1]);  axis(lx, 'off');
key = {1, 'configuration A'; 2, 'configuration B'; 3, '\omega_1-\omega_2, upward'; 4, '\omega_1-\omega_2, downward'; 5, 'cases 1-9'};
xk = [0.0 0.165 0.33 0.495 0.67];
for j = 1:5
    g = key{j, 1};  x0 = xk(j);
    plot(lx, x0, 0.70, mk{g}, 'Color', col{g}, 'MarkerFaceColor', col{g}, 'MarkerSize', 5);  text(x0 + 0.015, 0.70, key{j, 2}, 'Parent', lx, 'FontSize', 8);
end
plot(lx, 0.79, 0.70, 'o', 'Color', [0.3 0.3 0.3], 'MarkerFaceColor', [0.3 0.3 0.3], 'MarkerSize', 4.5);  text(0.805, 0.70, 'simulation', 'Parent', lx, 'FontSize', 8);
plot(lx, 0.79, 0.25, 'o', 'Color', [0.3 0.3 0.3], 'MarkerFaceColor', 'w', 'MarkerSize', 7);  text(0.805, 0.25, 'theory, same collision', 'Parent', lx, 'FontSize', 8);
plot(lx, [0.0 0.035], [0.25 0.25], '-', 'Color', kc, 'LineWidth', 1.3);  text(0.045, 0.25, 'theory sweep, \kappa\sigma = 2\pi', 'Parent', lx, 'FontSize', 8);
plot(lx, [0.33 0.365], [0.25 0.25], '--', 'Color', kc, 'LineWidth', 1.3);  text(0.375, 0.25, 'theory sweep, \kappa\sigma = 1.5\pi', 'Parent', lx, 'FontSize', 8);
if ~isempty(h), saveFigure(h, P, 'CutoffComparison', 17.5, 7.5); end
% ---------------- log
logMessage(fid, '    N cut-off: omega_s/N = %s\n', sprintf('%.4f ', ws));
logMessage(fid, '      sheet F-(178)/F(0.97N) = %s\n', sprintf('%.3g ', nrm(Fd, ws, wsMax)));
logMessage(fid, '      sheet F+(5)/F(0.97N)   = %s\n', sprintf('%.3g ', nrm(Fu, ws, wsMax)));
logMessage(fid, '      tube F-(30)/F(0.97N)   = %s\n', sprintf('%.3g ', nrm(Ft, ws, wsMax)));
logMessage(fid, '      |Cg_z(0.97N)|/|Cg_z|   = %s\n', sprintf('%.3g ', Gz(wsMax, fN)./Gz(ws, fN)));
logMessage(fid, '    f cut-off: omega_d/f = %s\n', sprintf('%.3g ', xd));
logMessage(fid, '      tube F+/F(17f)  = %s\n', sprintf('%.3g ', nrm(Td, xd, xdMin)));
logMessage(fid, '      |Cg_z(17f)|/|Cg_z| = %s\n', sprintf('%.3g ', Gz(wd, wd/xdMin)./Gz(wd, wd./xd)));
for i = 1:size(R, 1)
    logMessage(fid, '    group %d: x = %.3f, F_DNS/F_th = %.2f\n', R(i, 3), R(i, 1), R(i, 2));
end
end

function P = beamFlux(k, om, f)
% energy flux of a Gaussian tube beam of unit w amplitude and unit width
[u, v, ~, r] = sheetPolarization(k, om, f);
[cx, cy, cz] = groupVelocity(1, f, k(1), k(2), k(3));
P = (0.25*(abs(u)^2 + abs(v)^2 + 1) + 0.25*abs(r)^2)*norm([cx cy cz])*pi;
end
