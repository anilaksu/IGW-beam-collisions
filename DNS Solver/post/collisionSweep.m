function d = collisionSweep(runDir)
%COLLISIONSWEEP  downward sum-frequency beam of a collision of configuration A
% Flux through the planes 0.3 <= z_c - z <= 1.8 (mean, range, detection limit from the
% upward flux far above), normalized by alpha^2 P1 of the measured omega1 beam; direction
% on z = z_c - 0.9; tube-beam solution for the nominal beams and the wedge criterion.
M = readRunMeta(runDir);  b1 = M.beam(1);  b2 = M.beam(2);  k1 = b1.k;  k2 = b2.k;
ZS = 0.3:0.15:1.80001;
d.run = M.name;  d.phi = atan2(k2(2), k2(1))*180/pi;
[P1, ~, A1] = beamMeasure(M, fluxVector(M, 0), b1);
[dn, up] = fluxProfile(M, 2, ZS);
noise = max(abs(up(ZS >= 1.49)));
T = ttSecondaryFlux(k1, k2, b1.amp, b2.amp, b1.sigma, +1, 721);
Pn = ttTubePower(k1, b1.amp, b1.sigma);
psiMean = fluxDirection(M, 2, b1.xc(3) - 0.9);
[wd, wup] = wedgeRays(k1, k2, +1, M.f);  wd = wd(~wup);
nrm = A1^2*P1;
d.P1_over_nominal = P1/Pn;  d.alpha = A1;
d.Fn_dns = mean(dn)/nrm;  d.Fn_range = [min(dn), max(dn)]/nrm;  d.Fn_noise = noise/nrm;
d.resolved = mean(dn) > 5*noise;
d.Fn_th = T.dn/(b1.amp^2*Pn);  d.Fn_up_th = T.up/(b1.amp^2*Pn);
d.psi_dns = psiMean;  d.psi_th = angle(sum(max(T.dFdn, 0).*exp(1i*T.psi)))*180/pi;
if isempty(wd), d.psi_wedge = NaN; else, d.psi_wedge = wd(1); end
end
