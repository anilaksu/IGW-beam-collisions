function T = ttSecondaryFluxGeneral(k1, k2, A1, A2, B1, B2, pm, npsi, nkap, kmaxScale)
%TTSECONDARYFLUXGENERAL  secondary flux of beams with envelopes exp(-x'B_i x/2)
% General (complex, symmetric) inverse-width matrices B_i across the rays: the spectrum
% of the product of the envelopes is (2 pi)^(3/2) det(B)^(-1/2) exp(-q'B^-1 q/2),
% B = B1 + B2, and the envelope gradients give the factors B_i B^-1 q.  See
% ttSecondaryFlux for the outputs.
if nargin < 8, npsi = 721; end
if nargin < 9, nkap = 2000; end
if nargin < 10, kmaxScale = []; end
[K, W, ~, kap, psi, side, sz] = coneSpectrum(k1, k2, A1, A2, B1, B2, pm, npsi, nkap, kmaxScale, true);
T.psi = psi;  names = {'up', 'dn'};  dk = kap(2) - kap(1);
for j = 1:2
    Wj = reshape(W{j}, sz);  Kz = reshape(K{j}(3, :), sz);  om = side.om;
    p = (om^2 - 1)./(om*Kz).*Wj;
    dF = side.s(j)*0.5*real(conj(Wj).*p).*repmat(kap(:), 1, npsi)/(4*pi^2);
    e = sum(dF, 1)*dk;
    T.(['dF' names{j}]) = e;
    T.(names{j}) = sum(e(1:end-1))*(psi(2) - psi(1));
end
end
