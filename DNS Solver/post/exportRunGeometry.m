function exportRunGeometry(runsDir, file)
%EXPORTRUNGEOMETRY  mother waves of the simulated collisions, for the profile theory
% Writes one line per simulated collision (Gaussian runs of Fig. SimulatedCollisions
% and the conical collisions): family (1: A sum, 2: B sum, 3: difference up,
% 4: difference down, 5: conical head-on, 6: conical co-directional), phi (deg),
% k1 (3), k2 (3), A2/A1, sigma, distance of the generators.
fam = {'pedal_phi%d_eps1e-3', [30 60 90 120 150];  'ref_phi%d', [30 60 90 120 150]; ...
       'dif_up_th14_phi%d', [90 120 150];  'dif_dn_th11_phi%d', [60 90 120]; ...
       'conical_headon', 180;  'conical_codir', 0};
fid = fopen(file, 'w');
fprintf(fid, '# family (1: A sum, 2: B sum, 3: difference up, 4: difference down, 5: conical head-on, 6: conical co-directional),\n');
fprintf(fid, '# phi (deg), k1x k1y k1z, k2x k2y k2z, A2/A1, sigma, distance of the generators (units lambda_x = N = 1)\n');
for c = 1:size(fam, 1)
    for ph = fam{c, 2}
        name = fam{c, 1};  if any(name == '%'), name = sprintf(name, ph); end
        M = readRunMeta(fullfile(runsDir, name));  b1 = M.beam(1);  b2 = M.beam(2);
        fprintf(fid, '%d %d %.15g %.15g %.15g %.15g %.15g %.15g %.15g %.15g %.15g\n', c, ph, b1.k, b2.k, ...
                b2.amp/b1.amp, b1.sigma, b1.distance);
    end
end
fclose(fid);
end
