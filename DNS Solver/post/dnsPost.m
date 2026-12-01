%% dnsPost.m  --  post-processing of the viscous numerical simulations (IGWBeamDNS)
% Analyses the time-harmonic output of the simulations of section IV of the manuscript and
% writes (1) the tables that main.m (MATLAB Codes) overlays on the theory, in its
% dnsdata folder, (2) the figures of the simulations (Grid, MotherWaves3D,
% MotherWavesCompact, ConicalSections) in the figs folder, and (3) the numbers
% quoted in the manuscript in dnsPost_log.txt.  The simulations are read from
% P.runsDir/<run>/ (meta.json, harm_<var>_<i>.c128, written by the solver in ../src).
% Runs with the sech and super-Gaussian mother waves carry the suffixes _sech and _sg.
% Compatible with MATLAB R2015a and Octave.
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
addpath(here);  addpath(fullfile(here, '..', '..', 'MATLAB Codes', 'functions'));
%% ------------------------------ options ----------------------------------
P.runsDir = fullfile(here, '..', 'runs');                        % simulation output
P.dnsDir  = fullfile(here, '..', '..', 'MATLAB Codes', 'dnsdata');  % tables for main.m
P.figDir  = fullfile(here, '..', '..', 'figs');                  % figures
P.png     = false;
doGauss    = true;     % analyses of the Gaussian tube-beam simulations (tables of main.m)
doFigures  = true;     % figures of the simulations
doProfiles = true;     % simulations with sech and super-Gaussian mother waves (if present)
doSheet    = true;     % sheet-like right-angle collision (upward sum-frequency beam)
if ~exist(P.figDir, 'dir'), mkdir(P.figDir); end
if ~exist(P.dnsDir, 'dir'), mkdir(P.dnsDir); end
fid = fopen(fullfile(here, 'dnsPost_log.txt'), 'w');
logMessage(fid, 'dnsPost.m   %s   runs: %s\n', datestr(now), P.runsDir);
rp = @(name) fullfile(P.runsDir, name);
famA = [30 60 90 120 150];  famB = [30 60 90 120 150];  famU = [90 120 150];  famD = [60 90 120];
nmA = @(p, s) sprintf('pedal_phi%d_eps1e-3%s', p, s);  nmB = @(p, s) sprintf('ref_phi%d%s', p, s);
nmU = @(p, s) sprintf('dif_up_th14_phi%d%s', p, s);    nmD = @(p, s) sprintf('dif_dn_th11_phi%d%s', p, s);

if doGauss
%% ------------- 1. tube-beam solution of the simulated configurations (theory_*.txt)
logMessage(fid, '\n[1] tube-beam solution vs. obliqueness (kappa sigma = 1.5 pi)\n');
phis = 2.5:2.5:177.5;  hdr = 'tube theory, kappa sigma = 1.5 pi: phi, F/(alpha^2 P1), psi flux-weighted, psi wedge, F other side';
writeTable(fullfile(P.dnsDir, 'theory_sum_dn_th20.txt'), theoryCurve(20, false, +1, 'dn', phis), hdr);
writeTable(fullfile(P.dnsDir, 'theory_dif_up_th14.txt'), theoryCurve(14, false, -1, 'up', phis), hdr);
writeTable(fullfile(P.dnsDir, 'theory_dif_dn_th11.txt'), theoryCurve(11, true, -1, 'dn', phis), hdr);
K = 2*pi;  k1 = [K 0 -K/tan(asin(0.5))];  TM = zeros(numel(phis), 4);  P1 = ttTubePower(k1, 1, 0.75);
for i = 1:numel(phis)
    p = phis(i)*pi/180;  k2 = [K*cos(p), K*sin(p), K/tan(asin(0.3))];  A2 = sqrt(P1/ttTubePower(k2, 1, 0.75));
    T = ttSecondaryFlux(k1, k2, 1, A2, 0.75, +1, 361, 2000);
    TM(i, :) = [phis(i), T.dn/P1, T.up/P1, abs(angle(sum(max(T.dFdn, 0).*exp(1i*T.psi)))*180/pi)];
end
writeTable(fullfile(P.dnsDir, 'theory_main_sum.txt'), TM, ...
    'manuscript configuration, tube theory, kappa sigma = 1.5 pi: phi, F-/(alpha^2 P1), F+/(alpha^2 P1), psi flux-weighted (deg)');
exportRunGeometry(P.runsDir, fullfile(P.dnsDir, 'dns_geometry.txt'));

%% ------------- 2. fluxes and directions of the simulated secondary beams
logMessage(fid, '\n[2] simulated secondary beams (Gaussian tube beams, kappa sigma = 1.5 pi)\n');
SA = [];  for p = famA, SA = [SA, surfaceData(rp(nmA(p, '')), 'A')]; end %#ok<AGROW>
SB = [];  for p = famB, SB = [SB, surfaceData(rp(nmB(p, '')), 'B')]; end %#ok<AGROW>
rows = [];
for p = famA
    d = collisionSweep(rp(nmA(p, '')));  s = SA([SA.phi] == p);
    if p >= 120                    % below the forced response: planes 1.5-2.1 (surfaceData)
        lo = min(s.Fn);  hi = max(s.Fn);  rows = [rows; p, 0.5*(lo + hi), lo, hi, d.Fn_noise, s.psi(s.z == 1.8)]; %#ok<AGROW>
    else
        rows = [rows; p, d.Fn_dns, d.Fn_range, d.Fn_noise, d.psi_dns]; %#ok<AGROW>
    end
    logMessage(fid, '    A, phi = %3d: F/(a^2 P1) DNS %.4g, theory %.4g, up(theory) %.2g, psi DNS %.1f, theory %.1f, wedge %.1f, P1/Pnom %.3f\n', ...
               p, rows(end, 2), d.Fn_th, d.Fn_up_th, rows(end, 6), d.psi_th, d.psi_wedge, d.P1_over_nominal);
end
writeTable(fullfile(P.dnsDir, 'dns_main_sum.txt'), rows, 'manuscript configuration, alpha = 0.95e-3: phi, F/(alpha^2 P1), min, max, detection limit, psi');
rows = [];
for p = famB
    d = refSweep(rp(nmB(p, '')));  nrm = d.eps^2*d.P1;
    rows = [rows; p, d.Fn_dns, d.F_dn_range/nrm, d.Fn_noise, d.resolved, d.psi_mean]; %#ok<AGROW>
    logMessage(fid, '    B, phi = %3d: F/(a^2 P1) DNS %.4g (resolved %d), theory nominal %.4g, measured %.4g, psi DNS %.1f, theory %.1f, wedge %.1f\n', ...
               p, d.Fn_dns, d.resolved, d.Fn_th_nominal, d.Fn_th_measured, d.psi_mean, d.psi_th, d.psi_wedge);
end
writeTable(fullfile(P.dnsDir, 'dns_ref_sum.txt'), rows, 'reference configuration: phi, F/(alpha^2 P1), min, max over planes, detection limit, resolved, psi');
for key = {'A', 'B'}
    S = SA;  if strcmp(key{1}, 'B'), S = SB; end
    rows = [];  for s = S, rows = [rows; s.phi*ones(numel(s.z), 1), s.z(:), s.Fn(:), s.psi(:)]; end %#ok<AGROW>
    writeTable(fullfile(P.dnsDir, ['dns_surfaces_sum_' key{1} '.txt']), rows, ...
               'phi, distance z_c - z of the plane below the collision point, F/(alpha^2 P1), psi (deg)');
end
DF = struct('up', [], 'dn', []);
for p = famU, DF.up = [DF.up, difAnalysis(rp(nmU(p, '')))]; end
for p = famD, DF.dn = [DF.dn, difAnalysis(rp(nmD(p, '')))]; end
nm = {'up', 'dif_up_th14';  'dn', 'dif_dn_th11'};
for c = 1:2
    D = DF.(nm{c, 1});  rows = [];  rs = [];
    for d = D
        rows = [rows; d.phi, d.Fn0_mean, d.psi_dns_mean]; %#ok<AGROW>
        rs = [rs; d.phi*ones(numel(d.R), 1), d.R(:), d.Fn0(:), abs(d.psi_dns_mean)*ones(numel(d.R), 1)]; %#ok<AGROW>
        logMessage(fid, '    difference %s, phi = %3.0f: F/(a^2 P1) DNS %.4g (at the collision), theory %.4g, psi DNS %.1f, theory %.1f, decay %.3f per lambda_x\n', ...
                   nm{c, 1}, d.phi, d.Fn0_mean, d.Fn_th, d.psi_dns_mean, d.psi_th, d.alpha);
    end
    writeTable(fullfile(P.dnsDir, ['dns_' nm{c, 2} '.txt']), rows, 'difference beams: phi, F/(alpha^2 P1) at the collision, psi');
    writeTable(fullfile(P.dnsDir, ['dns_surfaces_' nm{c, 2} '.txt']), rs, ...
               'phi, radius R of the cylinder, F/(alpha^2 P1) extrapolated to the collision point, |psi| (deg)');
end
% energy flux at the distances s along the ray of each secondary beam (no viscous correction)
fam = {'A', nmA, famA, 'sum_A';  'B', nmB, famB, 'sum_B';  'dif_up', nmU, famU, 'dif_up_th14';  'dif_dn', nmD, famD, 'dif_dn_th11'};
for c = 1:size(fam, 1)
    rows = [];
    for p = fam{c, 3}
        d = raySamples(rp(fam{c, 2}(p, '')), fam{c, 1});
        rows = [rows; p*ones(numel(d.s), 1), d.s(:), d.Fn(:), d.decay_rate*ones(numel(d.s), 1)]; %#ok<AGROW>
    end
    writeTable(fullfile(P.dnsDir, ['dns_ray_' fam{c, 4} '.txt']), rows, ...
               'phi, distance s along the ray from the collision point, F/(alpha^2 P1) (not corrected for viscous decay), viscous decay rate per lambda_x');
end
% alpha^2 scaling (two amplitudes of the right-angle collision of configuration A)
AS = alphaScaling({rp('pedal_phi90_eps1e-3'), rp('pedal_phi90_eps2e-3')});
logMessage(fid, '    alpha^2 scaling: alpha = %.3e, %.3e; F/P1 ratio %.3f for an alpha ratio %.3f (alpha^2: %.3f)\n', AS(1).eps, AS(2).eps, ...
           (AS(2).Fdn_dns/AS(2).P1)/(AS(1).Fdn_dns/AS(1).P1), AS(2).eps/AS(1).eps, (AS(2).eps/AS(1).eps)^2);

%% ------------- 3. conical waves
logMessage(fid, '\n[3] conical waves\n');
H = conicalHeadon(rp('conical_headon'));  CD = conicalCodir(rp('conical_codir'));
writeTable(fullfile(P.dnsDir, 'dns_conical_headon_psi.txt'), [H.psi_bins(:), H.dFdpsi(:)], 'head-on, downward: psi (deg), dF/dpsi normalized');
writeTable(fullfile(P.dnsDir, 'dns_conical_summary.txt'), [H.Fn_dn, H.Fn_thd_dn, H.Fn_up_max_far, H.Fn_thd_up, CD.Fn_lobes, CD.Fn_thd_up], ...
           'kappa sigma = pi: head-on down DNS, dispersed; head-on up DNS bound, dispersed; co-dir up DNS bound, dispersed');
logMessage(fid, '    head-on: DNS %.3g (spread %.2f), tube %.3g, dispersed %.3g; upward bound %.3g (dispersed %.2g); P1/Pnom %.3f\n', ...
           H.Fn_dn, H.Fn_dn_spread, H.Fn_th_dn, H.Fn_thd_dn, H.Fn_up_max_far, H.Fn_thd_up, H.P1_over_nominal);
logMessage(fid, '    co-directional: lobes %.3g, plane %.3g; tube up %.3g, dispersed %.3g\n', CD.Fn_lobes, CD.Fn_plane, CD.Fn_th_up, CD.Fn_thd_up);

%% ------------- 4. phases relative to the simulated forcing
logMessage(fid, '\n[4] phase shifts of the simulated secondary beams relative to the simulated forcing\n');
names = [arrayfun(@(p) nmA(p, ''), famA, 'UniformOutput', false), arrayfun(@(p) nmB(p, ''), famB(1:4), 'UniformOutput', false), ...
         arrayfun(@(p) nmU(p, ''), famU, 'UniformOutput', false), arrayfun(@(p) nmD(p, ''), famD, 'UniformOutput', false)];
FP = struct();
for i = 1:numel(names)
    ph = phaseAnalysis(rp(names{i}));  f = forcingPhase(rp(names{i}), ph);  FP.(strrep(names{i}, '-', '_')) = f;
    logMessage(fid, '    %-22s Theta_th %6.1f, vs. theory %6.1f = forcing %6.1f + secondary %6.1f, Theta_DNS %6.1f (corr %.2f)\n', ...
               names{i}, f.Theta_th, f.Delta_R, f.Delta_F, f.Delta_sec, f.Theta_dns, f.corr_tube);
end
key = @(s) strrep(s, '-', '_');
writeTable(fullfile(P.dnsDir, 'dns_phase_main.txt'), cell2mat(arrayfun(@(p) [p, FP.(key(nmA(p, ''))).Theta_dns, FP.(key(nmA(p, ''))).Theta_th], famA.', 'UniformOutput', false)), ...
           'phi, Theta_w of the simulation relative to the simulated forcing, Theta_w of the tube-beam solution (deg)');
rows = [];  sets = {1, nmA, famA; 2, nmB, famB(1:4); 3, nmU, [120 150]; 4, nmD, famD};
for c = 1:4, for p = sets{c, 3}, rows = [rows; c, p, FP.(key(sets{c, 2}(p, ''))).Delta_sec]; end, end %#ok<AGROW>
writeTable(fullfile(P.dnsDir, 'dns_phase_errors.txt'), rows, 'collision (1: A sum, 2: B sum, 3: difference up, 4: difference down), phi, Theta_DNS - Theta_th (deg)');

%% ------------- 5. control-volume energy budget (Eq. CVBudget, Table CVBudget)
logMessage(fid, '\n[5] control-volume energy budget of the secondary harmonics (|x-xc|,|y-yc| <= 1.5, |z-zc| <= 1)\n');
cv = {1, nmA, [30 60 90 120], 'sum'; 2, nmB, [30 60 90], 'sum'; 3, nmU, famU, 'dif'; 4, nmD, famD, 'dif'};
rows = [];
for c = 1:size(cv, 1)
    for p = cv{c, 3}
        B = controlVolumeBudget(rp(cv{c, 2}(p, '')), 1.5, 1.0, cv{c, 4});
        rows = [rows; c, p, B.TnormP1, B.flux/B.T, B.Phi/B.T, B.residual, B.triad]; %#ok<AGROW>
    end
end
B = controlVolumeBudget(rp('conical_headon'), 1.5, 1.0, 'sum');  rows = [rows; 5, 180, B.TnormP1, B.flux/B.T, B.Phi/B.T, B.residual, B.triad];
writeTable(fullfile(P.dnsDir, 'dns_cv_budget.txt'), rows, ['collision (1: A sum, 2: B sum, 3: difference up, 4: difference down, ' ...
           '5: conical head-on), phi (deg), T/P_omega1, radiated flux/T, dissipation/T, residual/T, (T1 + T2 + T)/T']);
for i = 1:size(rows, 1)
    logMessage(fid, '    %d, phi = %3d: T/P1 = %.3g, radiated %.1f%%, dissipated %.1f%%, residual %.1f%%, triad %.1f%%\n', rows(i, 1:2), rows(i, 3), 100*rows(i, 4:7));
end
Bl = controlVolumeBudget(rp('pedal_phi90_late'), 1.5, 1.0, 'sum');  Bl2 = controlVolumeBudget(rp('pedal_phi90_late'), 2.3, 1.6, 'sum');
B2 = controlVolumeBudget(rp('pedal_phi90_eps1e-3'), 2.3, 1.6, 'sum');
logMessage(fid, '    A, phi = 90, residual: window 100-230 %.1f%% (larger box %.1f%%), window 240-370 %.1f%% (larger box %.1f%%)\n', ...
           100*rows(3, 6), 100*B2.residual, 100*Bl.residual, 100*Bl2.residual);

%% ------------- 6. mother waves (single-beam simulations) and carrier shift
logMessage(fid, '\n[6] simulated mother waves vs. the theory\n');
sb = {'single_beam_w1', 'single_beam_B', 'single_beam_C', 'single_beam_D'};  MW = [];
for i = 1:numel(sb)
    R = motherWaves(rp(sb{i}));  n = R.num;  R = rmfield(R, 'S');  MW = [MW, R]; %#ok<AGROW>
    cs = carrierShift(rp(sb{i}));
    logMessage(fid, ['    %-15s omega %.2f, kappa sigma %.2f pi, L_d %.2f, s_end %.2f: error %.1f%% (mean), %.1f%% (max), %.1f%% (end); ' ...
               'tube %.1f%% at x_c, %.1f%% at the end; F/F_th %.3f-%.3f, F/P at x_c %.3f; carrier shift %.4f (%.4f-%.4f), predicted %.4f\n'], ...
               sb{i}, n.omega, n.kappa_sigma/pi, n.L_d, n.s_end, 100*n.e_mean, 100*n.e_max, 100*n.e_end, 100*n.e0_at_0, 100*n.e0_end, ...
               n.F_ratio, n.F_over_P_at_0, cs.dk_measured, cs.dk_range, cs.dk_predicted);
end
if doFigures
    motherWavesCompactFigure(MW, P);
    gridFigure(rp('pedal_phi90_eps1e-3'), P);
    motherWaves3DFigure(rp('single_beam_w1'), rp('pedal_phi90_eps1e-3'), P);
    conicalSectionsFigure(rp('conical_headon'), H, P);
end
end

%% ------------- 7. sheet-like right-angle collision: upward sum-frequency beam
if doSheet && exist(fullfile(rp('sheet_phi90'), 'meta.json'), 'file')
    logMessage(fid, '\n[7] sheet-like mother waves, configuration A, phi = 90 deg\n');
    M = readRunMeta(rp('sheet_phi90'));  b1 = M.beam(1);  b2 = M.beam(2);
    for dz = [0.9 1.2 1.5 1.8]
        q = planeFlux(M, 2, b1.xc(3) + dz);  up = sum(q(:))*M.dA;  q = planeFlux(M, 2, b1.xc(3) - dz);  dn = -sum(q(:))*M.dA;
        logMessage(fid, '    |z - z_c| = %.1f: upward flux %.3e, downward %.3e, ratio %.4f\n', dz, up, dn, up/dn);
    end
    [B1, a1] = sheetMatrix(b1.k, b1.sigma, b1.sigma_h, []);  [B2, a2] = sheetMatrix(b2.k, b2.sigma, b2.sigma_h, []);
    T = ttSecondaryFluxGeneral(b1.k, b2.k, b1.amp*a1, b2.amp*a2, B1, B2, +1, 721, 3000);
    logMessage(fid, '    theory (Gaussian sheet-like beams): upward %.3e, downward %.3e, ratio %.4f\n', T.up, T.dn, T.up/T.dn);
    for i = 1:2
        Pm = beamMeasure(M, fluxVector(M, i - 1), M.beam(i), -0.6, 0.4, 3.5);
        Pn = ttTubePower(M.beam(i).k, M.beam(i).amp, 1)*M.beam(i).sigma*M.beam(i).sigma_h;
        logMessage(fid, '    mother wave %d: flux %.4e, nominal %.4e (ratio %.3f)\n', i, Pm, Pn, Pm/Pn);
    end
    rows = [];  kk = {'sheet_phi90_up', 1; 'sheet_phi90', 2};
    for i = 1:2
        ph = phaseAnalysis(rp('sheet_phi90'), kk{i, 1});  f = forcingPhase(rp('sheet_phi90'), ph);
        rows = [rows; kk{i, 2}, 90, f.Theta_dns, f.Theta_th]; %#ok<AGROW>
        logMessage(fid, '    %s: Theta_DNS %.1f (non-rotating solution for these beams %.1f; forcing %.1f, secondary %.1f)\n', ...
                   kk{i, 1}, f.Theta_dns, f.Theta_th, f.Delta_F, f.Delta_sec);
    end
    if doGauss
        for p = famU, f = FP.(key(nmU(p, '')));  rows = [rows; 3, p, f.Theta_dns, f.Theta_th]; end %#ok<AGROW>
        writeTable(fullfile(P.dnsDir, 'dns_phase_upward.txt'), rows, ['kind (1: sheet-like A, upward sum; 2: sheet-like A, downward sum; ' ...
                   '3: upward difference, theta2 = 14 deg), phi, Theta_w of the simulation relative to the simulated forcing, ' ...
                   'Theta_w of the non-rotating solution for the simulated beams (deg)']);
    end
end

%% ------------- 8. sech and super-Gaussian mother waves
% fluxes of the secondary beams for the three transverse profiles, normalized (i) as for the
% Gaussian runs, by alpha^2 P1 of the measured omega1 beam, and (ii) for mother waves with equal
% energy flux, F P_G/(A0^2 P1^2) (P_G: nominal flux of the Gaussian beam of amplitude A0), compared
% with the theory of main.m (theory_profiles.txt, theory_profiles_equal_flux.txt)
if doProfiles
    sufs = {'', '_sech', '_sg'};
    logMessage(fid, '\n[8] simulations with Gaussian, sech and super-Gaussian mother waves\n');
    TP = [];  TQ = [];
    if exist(fullfile(P.dnsDir, 'theory_profiles.txt'), 'file'), TP = readData(fullfile(P.dnsDir, 'theory_profiles.txt')); end
    if exist(fullfile(P.dnsDir, 'theory_profiles_equal_flux.txt'), 'file'), TQ = readData(fullfile(P.dnsDir, 'theory_profiles_equal_flux.txt')); end
    rows = [];
    for q = 0:2
        s = sufs{q + 1};
        for c = 1:6
            switch c
                case 1, ps = famA;  f = @(p) collisionSweep(rp(nmA(p, s)));
                case 2, ps = famB;  f = @(p) refSweep(rp(nmB(p, s)));
                case 3, ps = famU;  f = @(p) difAnalysis(rp(nmU(p, s)));
                case 4, ps = famD;  f = @(p) difAnalysis(rp(nmD(p, s)));
                case 5, ps = 180;   f = @(p) conicalHeadon(rp(['conical_headon' s]));
                case 6, ps = 0;     f = @(p) conicalCodir(rp(['conical_codir' s]));
            end
            for p = ps
                nm = {nmA(p, s), nmB(p, s), nmU(p, s), nmD(p, s), ['conical_headon' s], ['conical_codir' s]};
                if ~exist(fullfile(rp(nm{c}), 'harm_w_0.c128'), 'file'), continue; end
                d = f(p);  A0 = readRunMeta(rp(nm{c}));  A0 = A0.beam(1).amp;
                switch c
                    case 1
                        Fn = d.Fn_dns;  psi = d.psi_dns;  A1 = d.alpha;  pr = d.P1_over_nominal;
                        if p >= 120, S = surfaceData(rp(nm{c}), 'A');  Fn = 0.5*(min(S.Fn) + max(S.Fn));  psi = S.psi(S.z == 1.8); end
                    case 2, Fn = d.Fn_dns;  psi = d.psi_mean;  A1 = d.A1;  pr = d.P1/d.P1_nom;
                    case {3, 4}, Fn = d.Fn0_mean;  psi = d.psi_dns_mean;  A1 = d.eps;  pr = d.P1_over_nominal;
                    case 5, Fn = d.Fn_dn;  psi = NaN;  A1 = d.A1;  pr = d.P1_over_nominal;
                    case 6, Fn = d.Fn_lobes;  psi = NaN;  A1 = d.A1;  pr = d.P1_over_nominal;
                end
                Feq = Fn*(A1/A0)^2/pr;
                th = NaN(1, 3);
                if ~isempty(TP), j = find(TP(:, 1) == c & TP(:, 2) == p, 1);
                    if ~isempty(j), th(1:2) = TP(j, [3 6] + q); end, end
                if ~isempty(TQ), j = find(TQ(:, 1) == c & TQ(:, 2) == p, 1);
                    if ~isempty(j), th(3) = TQ(j, 3 + q); end, end
                rows = [rows; c, p, q, Fn, Feq, psi, th]; %#ok<AGROW>
                logMessage(fid, '    %-5s family %d, phi = %3d: F/(a^2 P1) DNS %.4g, theory %.4g; equal flux: DNS %.4g, theory %.4g; psi DNS %.1f, theory %.1f\n', ...
                           s, c, p, Fn, th(1), Feq, th(3), psi, th(2));
            end
        end
        if q > 0
            names = [arrayfun(@(p) nmA(p, s), famA, 'UniformOutput', false), arrayfun(@(p) nmB(p, s), famB(1:4), 'UniformOutput', false), ...
                     arrayfun(@(p) nmU(p, s), [120 150], 'UniformOutput', false), arrayfun(@(p) nmD(p, s), famD, 'UniformOutput', false)];
            for i = 1:numel(names)
                if ~exist(fullfile(rp(names{i}), 'harm_w_0.c128'), 'file'), continue; end
                ph = phaseAnalysis(rp(names{i}));  f = forcingPhase(rp(names{i}), ph);
                logMessage(fid, '    %-27s Theta_th %6.1f, Theta_DNS %6.1f (secondary %5.1f, forcing %6.1f)\n', names{i}, f.Theta_th, f.Theta_dns, f.Delta_sec, f.Delta_F);
            end
            if exist(fullfile(rp(['single_beam_w1' s]), 'harm_w_0.c128'), 'file')
                R = motherWaves(rp(['single_beam_w1' s]));  n = R.num;
                logMessage(fid, '    single beam %s: error %.1f%% (mean), %.1f%% (max); tube %.1f%% at x_c, %.1f%% at the end; F/F_th %.3f-%.3f\n', ...
                           s, 100*n.e_mean, 100*n.e_max, 100*n.e0_at_0, 100*n.e0_end, n.F_ratio);
            end
        end
    end
    if ~isempty(rows)
        writeTable(fullfile(P.dnsDir, 'dns_profiles.txt'), rows, ['family (as dns_geometry), phi, profile (0: Gaussian, 1: sech, 2: super-Gaussian), ' ...
                   'F/(alpha^2 P1) and F P_G/(A0^2 P1^2) (equal energy flux) of the simulation, psi of the simulation, ' ...
                   'F/(alpha^2 P1), psi and equal-flux F of the theory']);
    end
end
%% ------------- 9. control-volume energy budgets for the three profiles, simulations and theory
% As in the energy balance of the author's thesis (Aksu 2016, section 3.4.1): in the control
% volume |x - xc|, |y - yc| <= 1.5, |z - zc| <= 1, the energy that the mother waves lose to a
% secondary harmonic, T, leaves the volume as its energy flux or is dissipated inside it.
% Simulations: controlVolumeBudget; theory: cvTheory (inviscid transfer T = radiated flux,
% viscous decay of the radiated beam inside the volume).  T is normalized for mother waves
% with the energy flux of the Gaussian beams (as dns_profiles.txt).
if doProfiles
    logMessage(fid, '\n[9] control-volume energy budgets, Gaussian, sech and super-Gaussian mother waves\n');
    sufs = {'', '_sech', '_sg'};  prof = {'gauss', 'sech', 'supergauss'};
    cv = {1, nmA, [30 60 90 120], 'sum', +1, 'dn'; 2, nmB, [30 60 90], 'sum', +1, 'dn'; 3, nmU, famU, 'dif', -1, 'up'; ...
          4, nmD, famD, 'dif', -1, 'dn'; 5, @(p, s) ['conical_headon' s], 180, 'sum', +1, 'dn'};
    rows = [];
    for q = 0:2
        for c = 1:size(cv, 1)
            for p = cv{c, 3}
                rd = rp(cv{c, 2}(p, sufs{q + 1}));
                if ~exist(fullfile(rd, 'harm_w_0.c128'), 'file'), continue; end
                M = readRunMeta(rd);  b1 = M.beam(1);  A0 = b1.amp;
                B = controlVolumeBudget(rd, 1.5, 1.0, cv{c, 4});
                P1 = beamMeasure(M, fluxVector(M, 0), b1);  PG = ttTubePower(b1.k, A0, b1.sigma);  pr = P1/PG;
                Teq = B.TnormP1/(A0^2*pr^2);
                Mt = M;  Ct = cvTheory(Mt, 1.5, 1.0, cv{c, 5}, cv{c, 6}, b1.distance);
                [~, ~, ar] = transverseProfile(prof{q + 1}, 0, b1.sigma);
                Tth = Ct.F/(A0^2*PG)*(pi*b1.sigma^2/ar)^2;
                rows = [rows; c, p, q, Teq, B.flux/B.T, B.Phi/B.T, B.residual, B.triad, Tth, Ct.frad, Ct.fdiss]; %#ok<AGROW>
                logMessage(fid, ['    %-5s family %d, phi = %3d: T/(a_G^2 P_G) DNS %.4g, theory %.4g; radiated %.1f%% (theory %.1f%%), ' ...
                           'dissipated %.1f%% (theory %.1f%%), residual %.1f%%, triad %.1f%%\n'], sufs{q + 1}, c, p, Teq, Tth, ...
                           100*B.flux/B.T, 100*Ct.frad, 100*B.Phi/B.T, 100*Ct.fdiss, 100*B.residual, 100*B.triad);
            end
        end
    end
    writeTable(fullfile(P.dnsDir, 'dns_cv_profiles.txt'), rows, ['family (1: A sum, 2: B sum, 3: difference up, 4: difference down, ' ...
               '5: conical head-on), phi, profile (0: Gaussian, 1: sech, 2: super-Gaussian), simulation: T/(alpha_G^2 P_G), radiated/T, ' ...
               'dissipated/T, residual/T, (T1 + T2 + T)/T; theory: T/(alpha_G^2 P_G), radiated/T, dissipated/T']);
end
fclose(fid);
