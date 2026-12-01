function d = difAnalysis(runDir, Rs)
%DIFANALYSIS  difference-frequency beam of a tube-beam collision: simulation vs. theory
% The beams leave the collision region at 19-23 deg to the horizontal, so their energy
% flux is measured through the vertical cylinders r = R around the vertical through x_c
% (radial velocity and pressure interpolated by local RBF); the direction follows from the
% displacement of the flux-weighted azimuth (within +-30 deg of the peak) between the
% cylinders.  The flux is extrapolated to the collision point with the viscous decay
% exp(-(nu + kappa)|K|^2 s/|Cg|) at the radiated wavevector nearest to the carrier.
% Theory: tube-beam solution for the nominal beams and the wedge criterion.
if nargin < 2, Rs = [2.0 2.5 3.0]; end
M = readRunMeta(runDir);  b1 = M.beam(1);  b2 = M.beam(2);  k1 = b1.k;  k2 = b2.k;  xc = b1.xc;
[P1, ~, A1] = beamMeasure(M, fluxVector(M, 0), b1);
if k2(3) > 0, side = 'up'; else, side = 'dn'; end
I = {readHarmonic(M.dir, M, 'u', 3), readHarmonic(M.dir, M, 'v', 3), readHarmonic(M.dir, M, 'p', 3)};
F = zeros(size(Rs));  psim = F;  th = 2*pi*(0:143)/144;
for i = 1:numel(Rs)
    fl = cylinderFlux(M, I, xc, Rs(i), 3);
    F(i) = sum(fl(:));  prof = max(sum(fl, 2), 0);
    [~, j] = max(prof);  lobe = abs(angle(exp(1i*(th(:) - th(j))))) <= 30*pi/180;
    psim(i) = angle(sum(prof(lobe).*exp(1i*th(lobe(:)).')))*180/pi;
end
T = ttSecondaryFlux(k1, k2, b1.amp, b2.amp, b1.sigma, -1, 721, 3000);  Pn = ttTubePower(k1, b1.amp, b1.sigma);
dF = T.(['dF' side]);  psiTh = angle(sum(max(dF, 0).*exp(1i*T.psi)))*180/pi;
[wd, wup] = wedgeRays(k1, k2, -1, M.f);  wd = wd(wup == strcmp(side, 'up'));
nrm = A1^2*P1;
[alpha, thd, Kd] = viscousDecay(M, k1, k2, -1, side);
F0 = F.*exp(alpha*Rs/cos(thd));
cx = Rs.*cos(psim*pi/180);  cy = Rs.*sin(psim*pi/180);  px = polyfit(Rs, cx, 1);  py = polyfit(Rs, cy, 1);
d.run = M.name;  d.phi = atan2(k2(2), k2(1))*180/pi;  d.theta2 = atan(hypot(k2(1), k2(2))/abs(k2(3)))*180/pi;
d.side = side;  d.R = Rs;  d.Fn = F/nrm;  d.Fn0 = F0/nrm;  d.Fn0_mean = mean(F0(Rs <= 2.5))/nrm;
d.Fn0_spread = (max(F0) - min(F0))/mean(F0);  d.alpha = alpha;  d.K = norm(Kd);
d.Fn_mean = mean(F)/nrm;  d.Fn_spread = (max(F) - min(F))/mean(F);
d.Fn_th = T.(side)/(b1.amp^2*Pn);  d.psi_dns = psim;  d.psi_dns_mean = atan2(py(1), px(1))*180/pi;
d.psi_th = psiTh;  d.psi_wedge = wd;  d.P1_over_nominal = P1/Pn;  d.eps = A1;
end
