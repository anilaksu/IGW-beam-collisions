function F = fluxVector(M, ifreq)
%FLUXVECTOR  time-mean energy flux density 1/2 Re(P U*) of a harmonic (cell {Fx, Fy, Fz})
P = readHarmonic(M.dir, M, 'p', ifreq);  F = cell(1, 3);  c = 'uvw';
for j = 1:3, F{j} = 0.5*real(P.*conj(readHarmonic(M.dir, M, c(j), ifreq))); end
end
