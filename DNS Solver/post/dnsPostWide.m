%% dnsPostWide.m  --  post-processing of the simulations of section V for wide mother waves
% Gaussian tube beams with kappa sigma = 2 pi, focused at the collision point (casesWide.m),
% in which lateral dispersion and thin-beam effects are negligible (section II A).  Writes,
% in the formats of dnsPost.m, the tables that main.m (MATLAB Codes) overlays on the
% theory (dnsdata), the figures of the simulations (Grid, ControlVolume,
% MotherWaveError, ConicalSections), the control-volume budgets of Table CVBudget and dnsPostWide_log.txt.  The per-run data of the sech and
% super-Gaussian repeats are read from post/wide/*.mat (wideRunPost.m).
% Compatible with MATLAB R2015a and Octave.
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
addpath(here);  addpath(fullfile(here, '..', '..', 'MATLAB Codes', 'functions'));
P.runsDir = fullfile(here, '..', 'runs');  P.dnsDir = fullfile(here, '..', '..', 'MATLAB Codes', 'dnsdata');
P.figDir = fullfile(here, '..', '..', 'figs');  P.png = false;
doFigures = true;
fid = fopen(fullfile(here, 'dnsPostWide_log.txt'), 'w');
logMessage(fid, 'dnsPostWide.m   %s\n', datestr(now));
rp = @(name) fullfile(P.runsDir, name);  have = @(name) exist(fullfile(rp(name), 'harm_w_0.c128'), 'file') == 2;
sg = 1.0;  zsc = sg/0.75;                       % lengths of the compact-beam analysis scaled by sigma
famA = [30 60 90 120 150];  famB = [30 60 90 120];  famU = [90 120 150];  famD = [60 90 120];
nm = @(f, p, s) sprintf('wide%s_phi%d%s', f, p, s);

%% ------------- 1. tube-beam solution of the simulated configurations (theory_*.txt)
logMessage(fid, '\n[1] tube-beam solution vs. obliqueness (kappa sigma = 2 pi, f = 0)\n');
phis = 2.5:2.5:177.5;  hdr = 'tube theory, kappa sigma = 2 pi: phi, F/(alpha^2 P1), psi flux-weighted, psi wedge, F other side';
writeTable(fullfile(P.dnsDir, 'theory_sum_dn_th20.txt'), theoryCurve(20, false, +1, 'dn', phis, sg), hdr);
writeTable(fullfile(P.dnsDir, 'theory_dif_up_th14.txt'), theoryCurve(14, false, -1, 'up', phis, sg), hdr);
writeTable(fullfile(P.dnsDir, 'theory_dif_dn_th11.txt'), theoryCurve(11, true, -1, 'dn', phis, sg), hdr);
K = 2*pi;  k1 = [K 0 -K/tan(asin(0.5))];  TM = zeros(numel(phis), 4);  P1 = ttTubePower(k1, 1, sg);
for i = 1:numel(phis)
    p = phis(i)*pi/180;  k2 = [K*cos(p), K*sin(p), K/tan(asin(0.3))];  A2 = sqrt(P1/ttTubePower(k2, 1, sg));
    T = ttSecondaryFlux(k1, k2, 1, A2, sg, +1, 361, 2000);
    TM(i, :) = [phis(i), T.dn/P1, T.up/P1, abs(angle(sum(max(T.dFdn, 0).*exp(1i*T.psi)))*180/pi)];
end
writeTable(fullfile(P.dnsDir, 'theory_main_sum.txt'), TM, ...
    'manuscript configuration, tube theory, kappa sigma = 2 pi: phi, F-/(alpha^2 P1), F+/(alpha^2 P1), psi flux-weighted (deg)');

%% ------------- 2. simulated secondary beams: fluxes, directions, phases, ray samples
logMessage(fid, '\n[2] simulated secondary beams (Gaussian tube beams, kappa sigma = 2 pi, focused wave makers)\n');
pl = @(s, at) struct('ifreq', 2, 'pm', 1, 'side', s, 'surf', 'plane', 'at', at);
cy = @(s, at) struct('ifreq', 3, 'pm', -1, 'side', s, 'surf', 'cyl', 'at', at);
fam = {'A', famA, 'sum_A';  'B', famB, 'sum_B';  'U', famU, 'dif_up_th14';  'D', famD, 'dif_dn_th11'};
sray = 0.6:0.6:3.0;  R = struct();
for c = 1:size(fam, 1)
    rows = [];  surf = [];  ray = [];
    for p = fam{c, 2}
        r = nm(fam{c, 1}, p, '');  if ~have(r), logMessage(fid, '    %s not available\n', r);  continue; end
        M = readRunMeta(rp(r));
        if c <= 2
            if c == 1 && p <= 90, at = (0.9:0.15:1.8)*zsc; else, at = (1.5:0.15:2.1)*zsc; end   % below the forced response
            d = newRunAnalysis(rp(r), pl('dn', at));  det = max(abs(d.Fn_other(ceil(2*end/3):end)));   % upward flux on the farthest planes above
            zs = unique(round(at(1:2:end)*100)/100);  ps = zeros(size(zs));
            for j = 1:numel(zs), ps(j) = fluxDirection(M, 2, M.beam(1).xc(3) - zs(j)); end
            om = M.omegas(3);  dr = interp1(at, d.Fn, sray*om, 'linear', NaN);
            if c == 1
                rows = [rows; p, d.Fn_mean, min(d.Fn), max(d.Fn), det, d.psi_dns]; %#ok<AGROW>
            else
                rows = [rows; p, d.Fn_mean, min(d.Fn), max(d.Fn), det, d.Fn_mean > 5*det, d.psi_dns]; %#ok<AGROW>
            end
            surf = [surf; p*ones(numel(zs), 1), zs(:), interp1(at, d.Fn, zs).', ps(:)]; %#ok<AGROW>
            % ray samples: planes z_c - z = s sin(theta_s), sin(theta_s) = omega_s/N, every 0.6 lambda_x up to the bottom sponge layer
            sr = 0.6:0.6:(M.beam(1).xc(3) - min(M.z) - M.input.sponge_z - 0.1)/om;
            dR = newRunAnalysis(rp(r), pl('dn', sr*om));
            ray = [ray; p*ones(numel(sr), 1), sr(:), dR.Fn(:), -log(dR.decay(end)/dR.decay(1))/(sr(end) - sr(1))*ones(numel(sr), 1)]; %#ok<AGROW>
        else
            side = 'up';  if c == 4, side = 'dn'; end
            Rs = [2.0 2.5 3.0]*zsc;
            d = newRunAnalysis(rp(r), cy(side, Rs));
            rows = [rows; p, d.Fn0_mean, d.psi_dns]; %#ok<AGROW>
            surf = [surf; p*ones(numel(Rs), 1), Rs(:), d.Fn0(:), abs(d.psi_dns)*ones(numel(Rs), 1)]; %#ok<AGROW>
            % ray samples: cylinders R = s cos(theta_d), every 0.6 lambda_x up to the side sponge layers
            om = M.omegas(4);  sr = 0.6:0.6:(M.Lx/2 - M.input.sponge_x - 0.3)/sqrt(1 - om^2);
            dR = newRunAnalysis(rp(r), cy(side, sr*sqrt(1 - om^2)));
            ray = [ray; p*ones(numel(sr), 1), sr(:), dR.Fn(:), -log(dR.decay(end)/dR.decay(1))/(sr(end) - sr(1))*ones(numel(sr), 1)]; %#ok<AGROW>
        end
        R.(r) = d;
        logMessage(fid, '    %-14s F/(a^2 P1) DNS %.4g (%.4g-%.4g, at the collision %.4g), theory %.4g; psi DNS %.1f, theory %.1f; phase error %.1f (corr %.2f), Theta_th %.1f; P/Pnom %.3f %.3f, sigma %.3f %.3f\n', ...
                   r, d.Fn_mean, min(d.Fn), max(d.Fn), d.Fn0_mean, d.th.ideal, d.psi_dns, d.th.psi_ideal, d.Delta, d.corr, d.Theta_th, d.P1_nom, d.P2_nom, d.sigma);
    end
    if isempty(rows), continue; end
    switch c
        case 1, writeTable(fullfile(P.dnsDir, 'dns_main_sum.txt'), rows, 'configuration A, kappa sigma = 2 pi: phi, F/(alpha^2 P1), min, max, detection limit, psi');
        case 2, writeTable(fullfile(P.dnsDir, 'dns_ref_sum.txt'), rows, 'configuration B, kappa sigma = 2 pi: phi, F/(alpha^2 P1), min, max over planes, detection limit, resolved, psi');
        otherwise, writeTable(fullfile(P.dnsDir, ['dns_' fam{c, 3} '.txt']), rows, 'difference beams, kappa sigma = 2 pi: phi, F/(alpha^2 P1) at the collision, psi');
    end
    if c <= 2
        writeTable(fullfile(P.dnsDir, ['dns_surfaces_' fam{c, 3} '.txt']), surf, 'phi, distance z_c - z of the plane below the collision point, F/(alpha^2 P1), psi (deg)');
    else
        writeTable(fullfile(P.dnsDir, ['dns_surfaces_' fam{c, 3} '.txt']), surf, 'phi, radius R of the cylinder, F/(alpha^2 P1) extrapolated to the collision point, |psi| (deg)');
    end
    writeTable(fullfile(P.dnsDir, ['dns_ray_' fam{c, 3} '.txt']), ray, ...
               'phi, distance s along the ray from the collision point, F/(alpha^2 P1) (not corrected for viscous decay), viscous decay rate per lambda_x');
end
save(fullfile(here, 'wide', 'dnsPostWide_gauss.mat'), 'R');

%% ------------- 3. phases of the secondary beams
% Theta_DNS = Theta_th + Delta, Delta = arg sum W conj(W_th) on the measurement surface, W_th
% synthesized from the radiated spectrum of the theory for the (ideal, focused) mother waves
logMessage(fid, '\n[3] phases of the simulated secondary beams\n');
rows = [];  err = [];  up3 = [];  key = {'A', famA, 1; 'B', famB, 2; 'U', famU, 3; 'D', famD, 4};
for c = 1:4
    for p = key{c, 2}
        r = nm(key{c, 1}, p, '');  if ~isfield(R, r), continue; end
        d = R.(r);  if d.corr < 0.5, continue; end          % phase not resolved (weak beam)
        if any(strcmp(r, {'wideA_phi150', 'wideB_phi120'})), continue; end   % below the detection limit
        err = [err; c, p, d.Delta]; %#ok<AGROW>
        if c == 1, rows = [rows; p, mod(d.Theta_th + d.Delta, 360), mod(d.Theta_th, 360)]; end %#ok<AGROW>
        if c == 3, up3 = [up3; 3, p, d.Theta_th + d.Delta, d.Theta_th]; end %#ok<AGROW>
    end
end
if ~isempty(rows), writeTable(fullfile(P.dnsDir, 'dns_phase_main.txt'), rows, 'phi, Theta_w of the simulation, Theta_w of the tube-beam solution (deg), kappa sigma = 2 pi'); end
if ~isempty(err), writeTable(fullfile(P.dnsDir, 'dns_phase_errors.txt'), err, 'collision (1: A sum, 2: B sum, 3: difference up, 4: difference down), phi, Theta_DNS - Theta_th (deg)'); end
U = readData(fullfile(P.dnsDir, 'dns_phase_upward.txt'));      % keep the sheet-like rows (kinds 1, 2)
writeTable(fullfile(P.dnsDir, 'dns_phase_upward.txt'), [U(U(:, 1) <= 2, :); up3], ...
    'kind (1: sheet-like A, upward sum; 2: sheet-like A, downward sum; 3: upward difference, theta2 = 14 deg, kappa sigma = 2 pi), phi, Theta_w of the simulation, Theta_w of the theory (deg)');
for i = 1:size(err, 1), logMessage(fid, '    collision %d, phi = %3d: Theta_DNS - Theta_th = %.1f deg\n', err(i, :)); end

%% ------------- 4. control-volume energy budget (post/wide/*.mat)
logMessage(fid, '\n[4] control-volume energy budget (|x-xc|,|y-yc| <= 2, |z-zc| <= 4/3)\n');
rows = [];  cv = {1, 'A', famA(1:4); 2, 'B', famB(1:3); 3, 'U', famU; 4, 'D', famD; 5, 'C', 180};
for c = 1:size(cv, 1)
    for p = cv{c, 3}
        f = fullfile(here, 'wide', [nm(cv{c, 2}, p, '') '.mat']);  if ~exist(f, 'file'), continue; end
        S = load(f);  B = S.R.cv;
        rows = [rows; c, p, B.TnormP1, B.flux/B.T, B.Phi/B.T, B.residual, B.triad]; %#ok<AGROW>
        logMessage(fid, '    %d, phi = %3d: T/P1 = %.3g, radiated %.1f%%, dissipated %.1f%%, residual %.1f%%, triad %.1f%%\n', ...
                   c, p, B.TnormP1, 100*B.flux/B.T, 100*B.Phi/B.T, 100*B.residual, 100*B.triad);
    end
end
if ~isempty(rows)
    writeTable(fullfile(P.dnsDir, 'dns_cv_budget.txt'), rows, ['collision (1: A sum, 2: B sum, 3: difference up, 4: difference down, ' ...
               '5: conical head-on), phi (deg), T/P_omega1, radiated flux/T, dissipation/T, residual/T, (T1 + T2 + T)/T; kappa sigma = 2 pi']);
end

%% ------------- 5. conical waves (head-on), mother waves and figures
r = nm('C', 180, '');
if have(r)
    logMessage(fid, '\n[5] conical waves, head-on, kappa sigma = 2 pi\n');
    dc = newRunAnalysis(rp(r), pl('dn', (1.8:0.15:2.1)*zsc));      % below the forced response
    du = newRunAnalysis(rp(r), pl('up', (1.8:0.15:2.1)*zsc));
    logMessage(fid, '    downward %.3g (theory %.3g), upward %.3g (theory %.3g): upper bounds %.3g, %.3g\n', ...
               dc.Fn_mean, dc.th.ideal, du.Fn_mean, du.th.ideal, max(abs(dc.Fn)), max(abs(du.Fn)));
    writeTable(fullfile(P.dnsDir, 'dns_conical_summary.txt'), [max(abs(dc.Fn)), dc.th.ideal, max(abs(du.Fn)), du.th.ideal, NaN, NaN], ...
               'kappa sigma = 2 pi: head-on down DNS bound, theory; head-on up DNS bound, theory; co-directional not simulated');
    if doFigures                                      % sections of the head-on field (Fig. ConicalSections)
        Ct = conicalFlux(0.5, 0.3, pi, 2*pi, +1, [], false);
        conicalSectionsFigure(rp(r), struct('psi_th', Ct.psi*180/pi, 'dFdpsi_thd', Ct.dFdn), P, [0.7 1.4 2.1 2.8]);
        Rs = headOnSectionsFigure(rp(r), P);           % sections at and below the collision point with the theory (Fig. HeadOnSections)
        logMessage(fid, '    sections: DNS/theory at z_c %.3f, phase %.1f deg, correlation %.3f; oppositely directed mother waves %.2f%%, %.2f%%\n', ...
                   abs(Rs.fit), angle(Rs.fit)*180/pi, Rs.corr, 100*Rs.parasitic);
    end
end
sb = {'wideSingle_w50', 'wideSingle_w30'};  MW = [];
for i = 1:numel(sb)
    if ~have(sb{i}), continue; end
    Rm = motherWaves(rp(sb{i}));  n = Rm.num;  Rm = rmfield(Rm, 'S');  MW = [MW, Rm]; %#ok<AGROW>
    logMessage(fid, '    %-15s omega %.2f, kappa sigma %.2f pi: error %.1f%% (mean), %.1f%% (max); tube %.1f%% at x_c, %.1f%% at the end; F/F_th %.3f-%.3f\n', ...
               sb{i}, n.omega, n.kappa_sigma/pi, 100*n.e_mean, 100*n.e_max, 100*n.e0_at_0, 100*n.e0_end, n.F_ratio);
end
if doFigures
    Ds = [];                                          % lateral dispersion from the wave maker (Fig. MotherWaveError)
    for i = 1:numel(sb), if have(sb{i}), Ds = [Ds, motherWavesDispersion(rp(sb{i}))]; end, end %#ok<AGROW>
    if ~isempty(Ds), motherWavesErrorFigure(Ds, P); end
    if have(nm('A', 90, '')), gridFigure(rp(nm('A', 90, '')), P); end
    controlVolumeSchematic(P);                       % schematic of the control-volume budget (Fig. ControlVolume)
end
%% ------------- 5b. near the cut-off frequencies (Figs. CutoffDNS, SecondaryEvolution and the cover image)
% simulations only (cases 7-9), and the time-resolved repeats of case 7 and case 10 (segment_omega in
% cases/cutoff_sum_phi90_tr.txt and cutoff_sum99_tr.txt) against the initial-value problem of Akylas &
% Karimi (2012) and the steady solution (collisionFieldPlanes.m); the figures need an OpenGL toolkit in Octave (qt, e.g. xvfb-run)
if doFigures && have('cutoff_sum_phi90') && have('cutoff_dif_phi20')
    cutoffSectionsFigure(rp('cutoff_sum_phi90'), rp('cutoff_dif_phi20'), P);
end
segRun = @(name) exist(fullfile(rp(name), 'segments.txt'), 'file') == 2;
if doFigures && segRun('cutoff_sum_phi90_tr') && segRun('cutoff_sum99_tr')
    Re = secondaryEvolutionFigure({rp('cutoff_sum_phi90_tr'), rp('cutoff_sum99_tr')}, P);
    logMessage(fid, '\n[5b] near-N growth: E/E_steady at the end %.3f, %.3f; E/E_(Akylas & Karimi) at the end %.3f, %.3f\n', Re.E{1}(end)/Re.Es(1), Re.E{2}(end)/Re.Es(2), ...
               Re.E{1}(end)/(Re.Eak(1)*(Re.t{1}(end) - 50)/50), Re.E{2}(end)/(Re.Eak(2)*(Re.t{2}(end) - 50)/50));
    coverImageFigure(rp('cutoff_sum99_tr'), 575, P, 'CoverImage', true);
end

%% ------------- 6. control-volume budgets for the three profiles (Table CVBudget)
% simulations: post/wide/*.mat (wideRunPost.m); theory: cvTheory for the ideal (focused) beams of
% each profile; T normalized for mother waves with the energy flux of the Gaussian beams
logMessage(fid, '\n[6] control-volume budgets, Gaussian, sech and super-Gaussian mother waves (|x-xc|,|y-yc| <= 2, |z-zc| <= 4/3)\n');
sufs = {'', '_sech', '_sg'};  prof = {'gauss', 'sech', 'supergauss'};
cvp = {1, 'A', famA(1:4), +1, 'dn'; 2, 'B', famB(1:2), +1, 'dn'; 3, 'U', famU(2:3), -1, 'up'; 4, 'D', famD, -1, 'dn'};
rows = [];
for q = 0:2
    for c = 1:size(cvp, 1)
        for p = cvp{c, 3}
            r = nm(cvp{c, 2}, p, sufs{q + 1});  f = fullfile(here, 'wide', [r '.mat']);
            if ~exist(f, 'file'), continue; end
            S = load(f);  if isfield(S.R, 'skipped'), continue; end
            M = readRunMeta(rp(r));  b1 = M.beam(1);  A0 = b1.amp;  B = S.R.cv;
            PG = ttTubePower(b1.k, A0, b1.sigma);  pr = S.R.P(1)/PG;
            Teq = B.TnormP1/(A0^2*pr^2);
            Ct = cvTheory(M, 2.0, 4/3, cvp{c, 4}, cvp{c, 5}, []);
            [~, ~, ar] = transverseProfile(prof{q + 1}, 0, b1.sigma);
            Tth = Ct.F/(A0^2*PG)*(pi*b1.sigma^2/ar)^2;
            rows = [rows; c, p, q, Teq, B.flux/B.T, B.Phi/B.T, B.residual, B.triad, Tth, Ct.frad, Ct.fdiss]; %#ok<AGROW>
            if q == 0                                    % row of Table CVBudget: T/P_omega1, simulation and theory
                logMessage(fid, '    Table CVBudget %-12s T/P1 (x1e-3) simulation %.3g, theory %.3g, ratio %.2f\n', r, 1e3*B.TnormP1, 1e3*B.TnormP1*Tth/Teq, Teq/Tth);
            end
            logMessage(fid, '    %-14s T/(a_G^2 P_G) DNS %.4g, theory %.4g; radiated %.1f%% (%.1f%%), dissipated %.1f%% (%.1f%%), residual %.1f%%\n', ...
                       r, Teq, Tth, 100*B.flux/B.T, 100*Ct.frad, 100*B.Phi/B.T, 100*Ct.fdiss, 100*B.residual);
        end
    end
end
% cases 1-4 (Table DNSParameters): only w and p of the secondary harmonic are stored, u, v and b are
% reconstructed in controlVolumeBudget; measured P_omega1/P_nominal of newRunsAnalysis.m
cv14 = {'wide_phi60', 'sum', 2, {+1, 'dn'}, 0.90, 'case 1';  'wide_phi60', 'dif', 3, {-1, 'up'}, 0.90, 'case 2';
        'cancel_sum_phi135', 'sum', 2, {+1, 'dn'; +1, 'up'}, 0.97, 'cases 3, 4'};
for j = 1:size(cv14, 1)
    if ~have(cv14{j, 1}), continue; end
    M = readRunMeta(rp(cv14{j, 1}));  b1 = M.beam(1);  A0 = b1.amp;  pr = cv14{j, 5};
    B = controlVolumeBudget(rp(cv14{j, 1}), 2.0, 4/3, cv14{j, 2}, cv14{j, 3});
    PG = ttTubePower(b1.k, A0, b1.sigma);  Teq = B.TnormP1/(A0^2*pr^2);  sd = cv14{j, 4};  F = 0;  Fr = 0;
    for q = 1:size(sd, 1)
        Ct = cvTheory(M, 2.0, 4/3, sd{q, 1}, sd{q, 2}, []);  F = F + Ct.F;  Fr = Fr + Ct.F*Ct.frad;
    end
    Tth = F/(A0^2*PG);
    logMessage(fid, '    Table CVBudget %-10s P_NL/P1 (x1e-3) simulation %.3g, theory %.3g, ratio %.2f; radiated %.1f%% (%.1f%%), dissipated %.1f%% (%.1f%%), imbalance %.1f%%, mother waves %.3f [reconstructed: %s]\n', ...
               cv14{j, 6}, 1e3*B.TnormP1, 1e3*B.TnormP1*Tth/Teq, Teq/Tth, 100*B.flux/B.T, 100*Fr/F, 100*B.Phi/B.T, 100*(1 - Fr/F), 100*B.residual, B.triad, B.reconstructed);
end
if ~isempty(rows)
    writeTable(fullfile(P.dnsDir, 'dns_cv_profiles.txt'), rows, ['family (1: A sum, 2: B sum, 3: difference up, 4: difference down), phi, ' ...
               'profile (0: Gaussian, 1: sech, 2: super-Gaussian), simulation: T/(alpha_G^2 P_G), radiated/T, dissipated/T, residual/T, ' ...
               '(T1 + T2 + T)/T; theory: T/(alpha_G^2 P_G), radiated/T, dissipated/T; kappa sigma = 2 pi, focused wave makers']);
end
fclose(fid);
