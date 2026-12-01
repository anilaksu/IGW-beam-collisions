function [K, W, wgt] = beamSpectrum(M, pm, side, d)
%BEAMSPECTRUM  radiated spectrum of the secondary beam for the mother waves of a simulation
% Gaussian tubes and sheet-like beams: closed-form Gaussian spectrum with the width
% matrices across the rays (ttSecondarySpectrum); sech and super-Gaussian tubes: grid
% route of profileSecondary.  d: distance of lateral dispersion ([]: ideal beams).
if nargin < 4, d = []; end
b1 = M.beam(1);  b2 = M.beam(2);  k1 = b1.k;  k2 = b2.k;
switch b1.profile
    case 'gauss'
        [B1, a1] = ttWidthMatrix(k1, b1.sigma, d);  [B2, a2] = ttWidthMatrix(k2, b2.sigma, d);
        [K, W, wgt] = ttSecondarySpectrum(k1, k2, b1.amp*a1, b2.amp*a2, B1, B2, pm, side);
    case 'sheet'
        [B1, a1] = sheetMatrix(k1, b1.sigma, b1.sigma_h, d);  [B2, a2] = sheetMatrix(k2, b2.sigma, b2.sigma_h, d);
        [K, W, wgt] = ttSecondarySpectrum(k1, k2, b1.amp*a1, b2.amp*a2, B1, B2, pm, side);
    otherwise
        R = profileSecondary(k1, k2, b1.amp, b2.amp, b1.sigma, b1.profile, pm, d);
        S = R.(['spec' upper(side(1)) side(2)]);  K = S.K;  W = S.W;  wgt = S.wgt;
end
end
