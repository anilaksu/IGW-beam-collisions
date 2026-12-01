%% casesWide.m  --  case files of the simulations of section V for wide mother waves
% Gaussian (and sech, super-Gaussian) tube beams with kappa sigma = 2 pi, generated
% d = 3 sigma upstream of the collision point by wave makers focused at the collision
% point (beam waist there): within +-sigma of the collision point the dispersion
% parameter of section II A is x <= 0.15 and the gradient ratio R <= 0.08, i.e. lateral
% dispersion and thin-beam effects are negligible.  Families (as for the compact beams):
%   A   omega1 = 0.5 up, omega2 = 0.3 down, sum frequency, phi = 30, 60, 90, 120, 150
%   B   theta1 = 35, theta2 = 20 deg (omega = sin theta), sum frequency, phi = 30, 60, 90, 120
%   U   theta1 = 35 up, theta2 = 14 deg down, difference (upward beam), phi = 90, 120, 150
%   D   theta1 = 35 up, theta2 = 11 deg up, difference (downward beam), phi = 60, 90, 120
%   C   configuration A, horizontally head-on (phi = 180), conical sum-frequency waves
% and single focused omega1 and omega2 beams (mother waves).  The amplitude alpha keeps the
% transferred fraction of the incoming power, alpha^2 F/(alpha^2 P1) of the tube-beam
% solution, below 2% (alpha = 3e-4 ... 2e-3).  The harmonics omega1, omega2, omega1 + omega2
% and, for the difference families, omega1 - omega2 are stored (indices 0-3 as for the compact beams).  Compatible with MATLAB R2015a and Octave.
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
addpath(here);  cdir = fullfile(here, '..', 'cases');
f = 0.012;  tp = 2*pi;  ks = 2*pi;  sg = ks/tp;  d = 3*sg;
ct = @(w) sqrt((1 - w^2)/(w^2 - f^2));
gridS = {'Nx', 132; 'Ny', 132; 'Nz', 192; 'Lx', 12.4; 'Ly', 12.4; 'Lz', 8.0; 'collision_x', 6.2; 'collision_y', 6.2; ...
         'sponge_x', 1.2; 'sponge_y', 1.2; 'sponge_z', 0.8};
gridD = gridS;  gridD{3, 2} = 296;                % difference frequencies: |K| ~ 24-36, finer z
base = {'N', 1.0; 'nu', 2e-6; 'kappa', 2e-6; 'dt', 0.1; 'order', 3; 'log_every', 100; 'checkpoint_every', 100000; ...
        'sponge_strength', 1.0; 'collision_z', 0.0; 'wavemaker', 'pedal'; 'viscous_compensation', 1; ...
        'z_basis', 'legendre'; 'final_fields', 0};
fam = {'A', 0.5, 0.3, -1, +1, [30 60 90 120 150], gridS, 3100, [133 307];
       'B', sind(35), sind(20), -1, +1, [30 60 90 120], gridS, 4000, [133 400];
       'U', sind(35), sind(14), -1, -1, [90 120 150], gridD, 6000, [200 600];
       'D', sind(35), sind(11), +1, -1, [60 90 120], gridD, 6000, [200 600];
       'C', 0.5, 0.3, -1, +1, 180, gridS, 3100, [133 307]};
prof = {'', 'gauss'; '_sech', 'sech'; '_sg', 'supergauss'};
list = {};
for i = 1:size(fam, 1)
    w1 = fam{i, 2};  w2 = fam{i, 3};  d2 = fam{i, 4};  pm = fam{i, 5};
    % pedal of the omega1 beam: narrower in z (kept clear of the bottom sponge layer), wider along
    % xi, with the width sigma across the ray in its vertical plane: sx^2 sin^2 + sz^2 cos^2 = sigma^2
    el = asin(w1);  sz1 = 0.8*sg;  sx1 = sqrt((sg^2 - sz1^2*cos(el)^2)/sin(el)^2);
    for ph = fam{i, 6}
        k1 = [tp 0 -tp*ct(w1)];  k2 = [tp*cosd(ph) tp*sind(ph) -d2*tp*ct(w2)];
        A2r = sqrt(ttTubePower(k1, 1, sg, f)/ttTubePower(k2, 1, sg, f));
        T = ttSecondaryFluxRot(k1, k2, 1, A2r, ttWidthMatrix(k1, sg, [], f), ttWidthMatrix(k2, sg, [], f), pm, f, 361, 1500);
        Fn = max(T.up, T.dn)/ttTubePower(k1, 1, sg, f);
        al = min(2e-3, max(3e-4, sqrt(0.02/max(Fn, 1e-30))));  al = round(al*1e4)/1e4;
        om = [w1, w2, w1 + w2];  if pm < 0, om = [w1, w2, w1 + w2, w1 - w2]; end   % harmonic 2: sum, 3: difference
        for p = 1:size(prof, 1)
            if ~strcmp(fam{i, 1}, 'C') || p == 1
                nm = sprintf('wide%s_phi%d%s', fam{i, 1}, ph, prof{p, 1});
                beams = {struct('w', w1, 'az', 0, 'dir', 1, 'ex', {{'pedal_sx', sx1; 'pedal_sz', sz1}}), ...
                         struct('w', w2, 'az', ph, 'dir', d2, 'ex', {{}})};
                writeCase(cdir, nm, sprintf('family %s, phi = %g deg, %s profile, kappa sigma = 2 pi, focused wave makers', fam{i, 1}, ph, prof{p, 2}), ...
                          f, [base; fam{i, 7}], beams, [al, al*A2r], sg, d, prof{p, 2}, om, fam{i, 8}, fam{i, 9});
                list{end+1} = nm;  %#ok<SAGROW>
                fprintf('%-22s alpha = %.4g  F/(alpha^2 P1) = %.3g\n', nm, al, Fn);
            end
        end
    end
end
% single focused mother waves (section V A)
for w = [0.5 0.3]
    nm = sprintf('wideSingle_w%02d', round(100*w));
    el = asin(w);  ex = {};
    if w == 0.5, ex = {'pedal_sx', sqrt((sg^2 - (0.8*sg)^2*cos(el)^2)/sin(el)^2); 'pedal_sz', 0.8*sg}; end
    g = gridS;  g{1, 2} = 168;  g{4, 2} = 16;  g{7, 2} = 8;      % longer in x: 9 lambda_x of ray downstream
    writeCase(cdir, nm, sprintf('single focused beam omega = %.1f N, kappa sigma = 2 pi', w), f, [base; g], ...
              {struct('w', w, 'az', 0, 'dir', 1, 'ex', {ex})}, 1e-3, sg, d, 'gauss', w, 3600, [200 360]);
    list{end+1} = nm;  %#ok<SAGROW>
end
fid = fopen(fullfile(cdir, 'wide_queue.txt'), 'w');  fprintf(fid, '%s\n', list{:});  fclose(fid);
