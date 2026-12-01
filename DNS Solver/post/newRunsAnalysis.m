%% newRunsAnalysis.m  --  additional collisions: simulations vs. the analytical solutions
% (1) regime of negligible lateral dispersion and thin-beam effects (wide_phi60: configuration
%     A, phi = 60 deg, kappa sigma = 2.5 pi, wave makers focused at the collision point);
% (2) k_z1 + k_z2 = 0 (cancel_sum_phi135); (3) k_z1 = k_z2, both beams from below
%     (cancel_dif_phi30, cancel_dif_phi90); (4) omega_s = 0.97 N (cutoff_sum_phi90);
% (5) omega_d = 1.2 f, f/N = 0.1 (cutoff_dif_phi20).  Case files: newCases.m.
% For each secondary beam: simulated flux (newRunAnalysis) against the rotating tube-beam
% solution for ideal, laterally dispersed and measured mother waves; for (1) also the
% vertical-velocity solution of Appendix D (f = 0, physical-space forcing) and the
% wide-beam ray results (Eq. PhaseShift and the wedge criterion).  Writes
% new_runs_log.txt and the table dns_new_runs.txt (dnsdata of main.m), summarized in Table DNSSummary.
% Compatible with MATLAB R2015a and Octave.
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
addpath(here);  addpath(fullfile(here, '..', '..', 'MATLAB Codes', 'functions'));
runsDir = fullfile(here, '..', 'runs');  dnsDir = fullfile(here, '..', '..', 'MATLAB Codes', 'dnsdata');
figDir = fullfile(here, '..', '..', 'figs');
if ~exist(dnsDir, 'dir'), mkdir(dnsDir); end
if ~exist(figDir, 'dir'), mkdir(figDir); end
fid = fopen(fullfile(here, 'new_runs_log.txt'), 'w');
logMessage(fid, 'newRunsAnalysis.m   %s\n', datestr(now));
pl = @(s, ifq, pm, at) struct('ifreq', ifq, 'pm', pm, 'side', s, 'surf', 'plane', 'at', at);
cy = @(s, ifq, pm, at) struct('ifreq', ifq, 'pm', pm, 'side', s, 'surf', 'cyl', 'at', at);
L = {'wide_phi60',        '(1) negligible dispersion, sum',   pl('dn', 2, +1, 2.5:0.25:3.5); ...
     'wide_phi60',        '(1) negligible dispersion, diff',  cy('up', 3, -1, [3.5 4.25 5]); ...
     'cancel_sum_phi135', '(2) k_z1 + k_z2 = 0, sum, down',   pl('dn', 2, +1, 1.5:0.15:2.1); ...
     'cancel_sum_phi135', '(2) k_z1 + k_z2 = 0, sum, up',     pl('up', 2, +1, 1.5:0.15:2.1); ...
     'cancel_dif_phi30',  '(3) k_z1 = k_z2, diff, phi = 30',  cy('dn', 2, -1, [3 4 5]); ...
     'cancel_dif_phi90',  '(3) k_z1 = k_z2, diff, phi = 90',  cy('dn', 2, -1, [2 2.5 3]); ...
     'cutoff_sum_phi90',  '(4) omega_s = 0.97 N, down',       pl('dn', 2, +1, 1.5:0.15:2.1); ...
     'cutoff_sum_phi90',  '(4) omega_s = 0.97 N, up',         pl('up', 2, +1, 1.5:0.15:2.1); ...
     'cutoff_dif_phi20',  '(5) omega_d = 1.2 f, up',          cy('up', 2, -1, [2 2.5 3])};
D = {};  tab = nan(size(L, 1), 12);
for i = 1:size(L, 1)
    rd = fullfile(runsDir, L{i, 1});
    if ~exist(fullfile(rd, sprintf('harm_w_%d.c128', L{i, 3}.ifreq)), 'file')
        logMessage(fid, '\n%s: %s not available\n', L{i, 2}, L{i, 1});  continue;
    end
    d = newRunAnalysis(rd, L{i, 3});  D{i} = d;
    logMessage(fid, '\n%s  (%s, omega = %.3g, %s beam, %s r/z = %s)\n', L{i, 2}, d.run, d.omega, d.side, d.surf, mat2str(d.at, 3));
    logMessage(fid, '    mother waves at the collision: P/P_nominal = %.2f, %.2f, sigma = %.3f, %.3f, A = %.3g, %.3g%s\n', ...
               d.P1_nom, d.P2_nom, d.sigma, d.A, ternary(d.focused, ' (focused wave makers)', ''));
    logMessage(fid, '    F/(alpha^2 P1): simulation %.3g (%.3g-%.3g; viscous decay removed %.3g)', d.Fn_mean, min(d.Fn), max(d.Fn), d.Fn0_mean);
    if strcmp(d.surf, 'plane'), logMessage(fid, ', opposite side %.3g', mean(d.Fn_other)); else, logMessage(fid, ', u_h %s', d.uv); end
    logMessage(fid, '\n    theory: ideal tubes %.3g, dispersed beams %.3g, measured beams %.3g; opposite side ideal %.3g, dispersed %.3g\n', ...
               d.th.ideal, d.th.disp, d.th.measured, d.th.other_ideal, d.th.other_disp);
    logMessage(fid, '    direction: simulation %.1f deg, theory %.1f (ideal) %.1f (dispersed); phase: Theta_th = %.1f deg, Delta = %.1f deg (correlation %.2f)\n', ...
               d.psi_dns, d.th.psi_ideal, d.th.psi_disp, d.Theta_th, d.Delta, d.corr);
    tab(i, :) = [i, d.omega, d.Fn_mean, d.Fn0_mean, d.th.ideal, d.th.disp, d.th.measured, d.psi_dns, d.th.psi_disp, d.Delta, d.corr, d.focused];
end
writeTable(fullfile(dnsDir, 'dns_new_runs.txt'), tab, ...
    'additional collisions (newRunsAnalysis.m): case, omega, F/(alpha^2 P1) simulation, viscous decay removed, theory ideal, dispersed, measured, psi simulation, psi theory, phase Delta (deg), correlation, focused');
%% analytical solutions in the regime of negligible dispersion (configuration A, phi = 60, kappa sigma = 2.5 pi)
logMessage(fid, '\n(1) analytical solutions, configuration A, phi = 60 deg, kappa sigma = 2.5 pi\n');
Dt = dimensionalSetup(0.005, 0.003, 60*pi/180, false, 0, 2.5*pi);
[xb, yb, zb] = collisionBox(Dt.k1, Dt.k2, Dt.sigma, Dt.xc, Dt.nsig, Dt.res);
P1v = beamPower(Dt.B1, Dt.N, Dt.g, Dt.rho0);  epsl = Dt.U0*Dt.kH/(2*pi*Dt.N);
K = 2*pi;  k1 = [K 0 -K*sqrt(1 - 0.25)/0.5];  k2 = [K*cosd(60), K*sind(60), K*sqrt(1 - 0.09)/0.3];  sg = 2.5*pi/K;
nmS = {'sum', 'difference'};  sd = {'dn', 'up'};
for j = 1:2
    pm = 3 - 2*j;
    R = collisionForcingW(Dt.B1, Dt.B2, xb, yb, zb, Dt.omega1, Dt.omega2, Dt.N, Dt.rho0, Dt.g, pm);
    Sf = secondaryFarField(xb, yb, zb, R, Dt.omega1 + pm*Dt.omega2, Dt.N, Dt.rho0, Dt.g, Dt.pad);  clear R
    for fq = [0 0.012]
        A2 = sqrt(ttTubePower(k1, 1, sg, fq)/ttTubePower(k2, 1, sg, fq));
        T = ttSecondaryFluxRot(k1, k2, 1, A2, ttWidthMatrix(k1, sg, [], fq), ttWidthMatrix(k2, sg, [], fq), pm, fq);
        Pq = ttTubePower(k1, 1, sg, fq);  s = sd{j};
        logMessage(fid, '    %s, %s beam: Cauchy tube-beam solution (f/N = %.3f) %.4g, direction %.1f deg, Theta_w = %.1f deg\n', nmS{j}, s, fq, ...
                   T.(s)/Pq, T.(['psi' upper(s(1)) s(2)]), T.(['ph' upper(s(1)) s(2)]));
    end
    logMessage(fid, '    %s: vertical-velocity solution (Appendix D, f = 0) up %.4g, down %.4g\n', nmS{j}, Sf.fluxUp/P1v/epsl^2, -Sf.fluxDn/P1v/epsl^2);
    [ps, up] = wedgeRays(k1, k2, pm, 0.012);  Th = secondaryPhase(0.5, 0.3, 0.012, 60*pi/180, pm, 1 - 2*strcmp(sd{j}, 'dn'));
    logMessage(fid, '    %s: wide-beam ray (wedge) direction %s deg, carrier phase Theta_w = %.1f deg (Eq. PhaseShift)\n', nmS{j}, mat2str(ps(up == strcmp(sd{j}, 'up')).', 4), Th*180/pi);
end
fclose(fid);
save(fullfile(here, 'new_runs.mat'), 'D', 'L', 'tab');
% (the former figure of cases 1-9, newRunsFigure.m, is no longer used: the results are in Table DNSSummary)
