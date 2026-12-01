function [mn, pk, cb, h] = fluxDirection(M, ifreq, z0)
%FLUXDIRECTION  flux-weighted mean and peak horizontal direction (deg) of the downward
% energy flux of a harmonic on the plane z = z0, from the horizontal spectra of p and w
[~, w, p] = planeFlux(M, ifreq, z0);
Wk = fft2(w);  Pk = fft2(p);
[KX, KY] = ndgrid(fftFreq(M.Nx, M.Lx), fftFreq(M.Ny, M.Ly));
q = max(-0.5*real(Pk.*conj(Wk)), 0);  ang = atan2(KY, KX);
mn = angle(sum(q(:).*exp(1i*ang(:))))*180/pi;
edges = linspace(-180, 180, 181);  [~, bin] = histc(ang(:)*180/pi, edges);  bin(bin == numel(edges)) = numel(edges) - 1;
h = accumarray(bin(bin > 0), q(bin > 0), [numel(edges) - 1, 1]);
cb = 0.5*(edges(1:end-1) + edges(2:end)).';  [~, j] = max(h);  pk = cb(j);
end

function k = fftFreq(n, L)
k = [0:ceil(n/2) - 1, -floor(n/2):-1].'/L;
end
