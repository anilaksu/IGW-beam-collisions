function writeCase(cdir, nm, desc, f, g, beams, A, sg, d, profile, om, nsteps, win)
%WRITECASE  IGWBeamDNS case file of focused tube beams (casesWide.m)
fid = fopen(fullfile(cdir, [nm '.txt']), 'w');
fprintf(fid, '# %s\n# written by post_m/casesWide.m\noutput_dir = runs/%s\nf = %g\nnsteps = %d\n', desc, nm, f, nsteps);
for j = 1:size(g, 1)
    if ischar(g{j, 2}), fprintf(fid, '%s = %s\n', g{j, 1}, g{j, 2}); else, fprintf(fid, '%s = %.10g\n', g{j, 1}, g{j, 2}); end
end
fprintf(fid, 'nbeams = %d\n', numel(beams));
for i = 1:numel(beams)
    b = beams{i};
    fprintf(fid, 'beam%d_omega = %.12g\nbeam%d_kh = %.15g\nbeam%d_azimuth_deg = %g\nbeam%d_dir = %d\nbeam%d_sigma = %.10g\nbeam%d_amp = %.6g\nbeam%d_distance = %.10g\nbeam%d_ramp = 10\nbeam%d_focus = 1\nbeam%d_profile = %s\n', ...
            i, b.w, i, 2*pi, i, b.az, i, b.dir, i, sg, i, A(i), i, d, i, i, i, profile);
    for j = 1:size(b.ex, 1), fprintf(fid, 'beam%d_%s = %.10g\n', i, b.ex{j, 1}, b.ex{j, 2}); end
end
fprintf(fid, 'harmonic_omegas = %s\nharmonic_t1 = %g\nharmonic_t2 = %g\n', ...
        strjoin(arrayfun(@(x) sprintf('%.12g', x), om, 'UniformOutput', false), ', '), win(1), win(2));
fclose(fid);
end
