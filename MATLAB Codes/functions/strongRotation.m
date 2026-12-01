function T = strongRotation(fL, nphi)
%STRONGROTATION  effect of strong rotation on the secondary beams (deep-ocean f/N)
% For the reference configuration B (theta1 = 35 deg, theta2 = 20 deg, i.e. omega1/N = 0.574,
% omega2/N = 0.342, upward omega1 beam, downward omega2 beam, sheet beams of equal energy
% flux) and the rotation ratios fL = f/N, over the obliquenesses phi = 3 ... 177 deg:
%   T(j, :) = [f/N, (f/omega2)^2, max shift of the upward and of the downward sum-frequency
%              beam direction relative to f = 0 (deg), max change of the upward and of the
%              downward flux relative to the f = 0 maximum of each beam, phase Theta_w of the
%              upward beam at phi = 90 deg (deg), minimum over phi of the upward flux]
% The frequencies are fixed by the f = 0 inclinations, as in the manuscript, so that the
% inclinations of the mother waves change with f (Eq. 47).  Requires omega2 > f.
if nargin < 2, nphi = 175; end
w1 = sin(35*pi/180);  w2 = sin(20*pi/180);
phi = linspace(3, 177, nphi)*pi/180;
T = nan(numel(fL), 8);
P0 = [];  F0 = [];
for j = 1:numel(fL)
    f = fL(j);
    psiU = nan(size(phi));  psiD = psiU;  FU = psiU;  FD = psiU;
    for k = 1:numel(phi)
        a = secondaryBeamAzimuths(w1, w2, 1, f, phi(k), -1, +1, +1);  if ~isempty(a), psiU(k) = a(1); end
        b = secondaryBeamAzimuths(w1, w2, 1, f, phi(k), -1, +1, -1);  if ~isempty(b), psiD(k) = b(1); end
        v = cauchyFlux(w1, w2, f, phi(k), -1, +1, +1);  if ~isempty(v), FU(k) = v(1); end
        v = cauchyFlux(w1, w2, f, phi(k), -1, +1, -1);  if ~isempty(v), FD(k) = v(1); end
    end
    Th = secondaryPhase(w1, w2, f, pi/2, +1, +1);  if isempty(Th), Th = NaN; end
    if j == 1, P0 = [psiU; psiD];  F0 = [FU; FD]; end
    T(j, :) = [f, (f/w2)^2, max(abs(psiU - P0(1, :)))*180/pi, max(abs(psiD - P0(2, :)))*180/pi, ...
               max(abs(FU - F0(1, :)))/max(F0(1, :)), max(abs(FD - F0(2, :)))/max(F0(2, :)), ...
               mod(Th*180/pi, 360), min(FU)];
end
end
