function Q = readHarmonic(runDir, M, var, ifreq)
%READHARMONIC  complex time-harmonic amplitude of a field of a simulation
% q = Re{Q exp(-i omega t)} of var = 'u', 'v', 'w', 'p' or 'b' at the frequency
% M.omegas(ifreq + 1) (file harm_<var>_<ifreq>.c128, layout [z][y][x], x fastest).
% Returns Q(ix, iy, iz), with iz = 1 at the top (z = +Lz/2).
fid = fopen(fullfile(runDir, sprintf('harm_%s_%d.c128', var, ifreq)), 'r');
if fid < 0, error('readHarmonic: no harmonic %s_%d in %s', var, ifreq, runDir); end
a = fread(fid, inf, 'double');  fclose(fid);
Q = reshape(complex(a(1:2:end), a(2:2:end)), M.Nx, M.Ny, M.Nz + 1);
end
