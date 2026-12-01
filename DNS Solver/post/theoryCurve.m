function out = theoryCurve(th2, up2, pm, side, phis, sigma)
%THEORYCURVE  tube-beam solution vs. obliqueness for the simulated reference collisions
% Beam 1 upward with theta1 = 35 deg along +x, beam 2 with theta2 (upward if up2) at the
% horizontal angle phi, kappa = 2 pi (lambda_x = 1), equal energy flux, kappa sigma = 1.5 pi.
% Columns: phi, F/(alpha^2 P1) of the secondary beam on side ('up'/'dn'), its flux-weighted
% direction (deg), the wedge direction for f/N = 0.012, and F/(alpha^2 P1) on the other side.
if nargin < 6, sigma = 0.75; end
K = 2*pi;  kv = @(th, ph, up) [K*cos(ph*pi/180), K*sin(ph*pi/180), (1 - 2*up)*K/tan(th*pi/180)];
k1 = kv(35, 0, true);  P1 = ttTubePower(k1, 1, sigma);  out = zeros(numel(phis), 5);
other = 'up';  if strcmp(side, 'up'), other = 'dn'; end
for i = 1:numel(phis)
    k2 = kv(th2, phis(i), up2);  A2 = sqrt(P1/ttTubePower(k2, 1, sigma));
    T = ttSecondaryFlux(k1, k2, 1, A2, sigma, pm, 361, 2000);
    dF = max(T.(['dF' side]), 0);
    if sum(dF) > 0, psi = angle(sum(dF.*exp(1i*T.psi)))*180/pi; else, psi = NaN; end
    [wd, wup] = wedgeRays(k1, k2, pm, 0.012, 40001);  wd = wd(wup == strcmp(side, 'up'));
    if isempty(wd), wd = NaN; end
    out(i, :) = [phis(i), T.(side)/P1, psi, wd(1), T.(other)/P1];
end
end
