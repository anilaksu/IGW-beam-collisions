%% newCases.m  --  case files of the additional collisions (IGWBeamDNS input, ../cases)
% (1) regime of negligible lateral dispersion and thin-beam effects: configuration A at
%     phi = 60 deg, kappa sigma = 2.5 pi, wave makers focused at the collision point;
% (2) cancelling vertical wavenumbers of the sum, k_z1 + k_z2 = 0;
% (3) cancelling vertical wavenumbers of the difference, k_z1 = k_z2 (both beams from below),
%     at phi = 30 deg (radiating) and phi = 90 deg (no radiation predicted);
% (4) sum frequency near N; (5) difference frequency near f (f/N = 0.1).
% The amplitude of beam 2 gives the energy flux of beam 1 (rotating polarizations).
% Compatible with MATLAB R2015a and Octave.
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
addpath(here);  cdir = fullfile(here, '..', 'cases');
tp = 2*pi;  ct = @(w, f) sqrt((1 - w^2)/(w^2 - f^2));
base = {'Nx', 96; 'Ny', 96; 'Nz', 144; 'Lx', 9.0; 'Ly', 9.0; 'Lz', 6.0; 'N', 1.0; 'nu', 2e-6; 'kappa', 2e-6; ...
        'dt', 0.1; 'order', 3; 'log_every', 100; 'checkpoint_every', 100000; 'sponge_strength', 1.0; ...
        'sponge_x', 1.0; 'sponge_y', 1.0; 'sponge_z', 0.6; 'collision_x', 4.5; 'collision_y', 4.5; ...
        'collision_z', 0.0; 'wavemaker', 'pedal'; 'viscous_compensation', 1; 'z_basis', 'legendre'};
bm = @(w, kh, az, d, sg, dist, ex) struct('w', w, 'kh', kh, 'az', az, 'dir', d, 'sigma', sg, 'd', dist, 'extra', {ex});
C = {};
% (1) negligible dispersion and thin-beam effects
s = 2.5*pi/tp;
C{end+1} = struct('name', 'wide_phi60', 'f', 0.012, 'A1', 3e-4, 'nsteps', 4200, 't', [200 420], 'harm', [0.5 0.3 0.8 0.2], ...
    'desc', 'Configuration A, phi = 60 deg, kappa sigma = 2.5 pi, wave makers focused at the collision point (beam waist): negligible lateral dispersion and thin-beam effects', ...
    'grid', {{'Nx', 160; 'Ny', 160; 'Nz', 240; 'Lx', 15.2; 'Ly', 15.2; 'Lz', 10.0; 'collision_x', 7.6; 'collision_y', 7.6; 'sponge_x', 1.5; 'sponge_y', 1.5; 'sponge_z', 1.0; 'harmonic_reduced', 1; 'final_fields', 0}}, ...
    'beams', {{bm(0.5, tp, 0, 1, s, 3*s, {'focus', 1; 'pedal_sx', 1.80; 'pedal_sz', 1.0}), bm(0.3, tp, 60, -1, s, 3*s, {'focus', 1})}});
% (2) k_z1 + k_z2 = 0
k2h = tp*ct(0.5, 0.012)/ct(0.4, 0.012);
C{end+1} = struct('name', 'cancel_sum_phi135', 'f', 0.012, 'A1', 1e-3, 'nsteps', 2600, 't', [100 260], 'harm', [0.5 0.4 0.9 0.1], ...
    'desc', 'omega1 = 0.5 up, omega2 = 0.4 down, k_z1 + k_z2 = 0 (kh2 = 0.756 kh1), phi = 135 deg, kappa1 sigma = 1.5 pi', 'grid', {{}}, ...
    'beams', {{bm(0.5, tp, 0, 1, 0.75, 2.5, {}), bm(0.4, k2h, 135, -1, 0.75, 2.5, {})}});
% (3) k_z1 = k_z2, both beams from below
k2b = tp*ct(0.5, 0.012)/ct(0.3, 0.012);
C{end+1} = struct('name', 'cancel_dif_phi30', 'f', 0.012, 'A1', 2e-3, 'nsteps', 3500, 't', [120 350], 'harm', [0.5 0.3 0.2 0.8], ...
    'desc', 'omega1 = 0.5 up, omega2 = 0.3 up (both from below), k_z1 - k_z2 = 0 (kh2 = 0.544 kh1), phi = 30 deg, kappa1 sigma = pi; the difference beam radiates long waves (lambda_h ~ 7), hence the wide domain', ...
    'grid', {{'Nx', 192; 'Ny', 192; 'Lx', 18.0; 'Ly', 18.0; 'collision_x', 9.0; 'collision_y', 9.0; 'sponge_x', 1.5; 'sponge_y', 1.5; 'harmonic_reduced', 1; 'final_fields', 0}}, ...
    'beams', {{bm(0.5, tp, 0, 1, 0.5, 2.5, {}), bm(0.3, k2b, 30, 1, 0.5, 2.5, {})}});
C{end+1} = struct('name', 'cancel_dif_phi90', 'f', 0.012, 'A1', 2e-3, 'nsteps', 3500, 't', [120 350], 'harm', [0.5 0.4 0.1 0.9], ...
    'desc', 'omega1 = 0.5 up, omega2 = 0.4 up (both from below), k_z1 - k_z2 = 0 (kh2 = 0.756 kh1), phi = 90 deg, kappa1 sigma = 1.5 pi: no difference beam predicted', 'grid', {{}}, ...
    'beams', {{bm(0.5, tp, 0, 1, 0.75, 2.5, {}), bm(0.4, k2h, 90, 1, 0.75, 2.5, {})}});
% (4) sum frequency near N
% (mother frequencies 0.13 apart, so that the harmonic analysis separates them; the slow
% vertical group velocity of the secondary beam, |Cg| ~ 0.03, needs the later window)
C{end+1} = struct('name', 'cutoff_sum_phi90', 'f', 0.012, 'A1', 1e-3, 'nsteps', 4000, 't', [180 400], 'harm', [0.55 0.42 0.97 0.13], ...
    'desc', 'omega1 = 0.55 up, omega2 = 0.42 down, omega_s = 0.97 N (near N), phi = 90 deg, kappa sigma = 1.5 pi', 'grid', {{}}, ...
    'beams', {{bm(0.55, tp, 0, 1, 0.75, 2.5, {}), bm(0.42, tp, 90, -1, 0.75, 2.5, {})}});
% (5) difference frequency near f
C{end+1} = struct('name', 'cutoff_dif_phi20', 'f', 0.1, 'A1', 1e-3, 'nsteps', 4500, 't', [150 450], 'harm', [0.7 0.58 0.12 1.28], ...
    'desc', 'f/N = 0.1, omega1 = 0.7 up, omega2 = 0.58 down, omega_d = 0.12 N = 1.2 f (near f), phi = 20 deg, kappa sigma = 1.5 pi', 'grid', {{'Nz', 192}}, ...
    'beams', {{bm(0.7, tp, 0, 1, 0.75, 2.5, {}), bm(0.58, tp, 20, -1, 0.75, 2.5, {})}});
for ic = 1:numel(C)
    c = C{ic};  f = c.f;  b = c.beams;  kv = cell(1, 2);
    for i = 1:2
        kv{i} = [b{i}.kh*cosd(b{i}.az), b{i}.kh*sind(b{i}.az), -b{i}.dir*b{i}.kh*ct(b{i}.w, f)];
    end
    A = [c.A1, c.A1*sqrt(ttTubePower(kv{1}, 1, b{1}.sigma, f)/ttTubePower(kv{2}, 1, b{2}.sigma, f))];
    g = base;
    for j = 1:size(c.grid, 1)
        i0 = find(strcmp(g(:, 1), c.grid{j, 1}));
        if isempty(i0), g(end+1, :) = c.grid(j, :); else, g{i0, 2} = c.grid{j, 2}; end
    end
    fid = fopen(fullfile(cdir, [c.name '.txt']), 'w');
    fprintf(fid, '# %s\n# written by post_m/newCases.m\noutput_dir = runs/%s\nf = %g\nnsteps = %d\n', c.desc, c.name, f, c.nsteps);
    for j = 1:size(g, 1)
        if ischar(g{j, 2}), fprintf(fid, '%s = %s\n', g{j, 1}, g{j, 2}); else, fprintf(fid, '%s = %.10g\n', g{j, 1}, g{j, 2}); end
    end
    fprintf(fid, 'nbeams = 2\n');
    for i = 1:2
        fprintf(fid, 'beam%d_omega = %.10g\nbeam%d_kh = %.15g\nbeam%d_azimuth_deg = %g\nbeam%d_dir = %d\nbeam%d_sigma = %.10g\nbeam%d_amp = %.6g\nbeam%d_distance = %.10g\nbeam%d_ramp = 10\n', ...
                i, b{i}.w, i, b{i}.kh, i, b{i}.az, i, b{i}.dir, i, b{i}.sigma, i, A(i), i, b{i}.d, i);
        for j = 1:size(b{i}.extra, 1), fprintf(fid, 'beam%d_%s = %g\n', i, b{i}.extra{j, 1}, b{i}.extra{j, 2}); end
    end
    fprintf(fid, 'harmonic_omegas = %s\nharmonic_t1 = %g\nharmonic_t2 = %g\n', strjoin(arrayfun(@(x) sprintf('%.10g', x), c.harm, 'UniformOutput', false), ', '), c.t(1), c.t(2));
    fclose(fid);
    fprintf('%-20s A2 = %.4g\n', c.name, A(2));
end
