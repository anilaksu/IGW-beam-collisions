function [q, w, p] = planeFlux(M, ifreq, z0)
%PLANEFLUX  vertical energy flux density 1/2 Re(P W*) of a harmonic on the plane z = z0
p = interpZ(M, readHarmonic(M.dir, M, 'p', ifreq), z0);  w = interpZ(M, readHarmonic(M.dir, M, 'w', ifreq), z0);
q = 0.5*real(p.*conj(w));
end
