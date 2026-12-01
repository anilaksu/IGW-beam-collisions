function T = ttSecondaryFlux(k1, k2, A1, A2, sigma, pm, npsi, nkap)
%TTSECONDARYFLUX  flux radiated at omega1 + pm*omega2 by two Gaussian tube beams
% w_i = A_i exp(-r_perp^2/2 sigma^2) exp(i k_i.(x - xc)), both centred on xc; exact
% Gaussian spectrum of the forcing of the non-rotating vertical-velocity equation
% (Appendix D), radiation condition, flux integrated over the dispersion cone (N = 1).
% Returns T.up, T.dn, T.psi (absolute horizontal angle, rad) and T.dFup, T.dFdn.
if nargin < 7, npsi = 721; end
if nargin < 8, nkap = 2000; end
[B1, ~] = ttWidthMatrix(k1, sigma);  [B2, ~] = ttWidthMatrix(k2, sigma);
T = ttSecondaryFluxGeneral(k1, k2, abs(A1), abs(A2), B1, B2, pm, npsi, nkap);
end
