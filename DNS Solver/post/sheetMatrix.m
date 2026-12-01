function [B, a] = sheetMatrix(k, sigma, sigmaH, d)
%SHEETMATRIX  inverse-width matrix of a sheet-like beam exp(-eta^2/2 sigma^2 - zeta^2/2 sigma_h^2)
% eta across the ray in its vertical plane, zeta horizontal across it; dispersed laterally
% over the distance d (d = []: none), q = sigma_h^2 + i omega_zz d/|Cg|, amplitude (sigma_h^2/q)^(1/2).
E = profileEnvelope(k, sigma, 'gauss', [], 16);
q = sigmaH^2;
if ~isempty(d)
    cg = ttGroupVelocity(k);  om = @(kk) sqrt((kk(1)^2 + kk(2)^2)/sum(kk.^2));  h = 1e-3*norm(k);
    wzz = (om(k + h*E.zeta) - 2*om(k) + om(k - h*E.zeta))/h^2;  q = q + 1i*wzz*d/norm(cg);
end
B = E.eta(:)*E.eta(:).'/sigma^2 + E.zeta(:)*E.zeta(:).'/q;  a = sqrt(sigmaH^2/q);
end
