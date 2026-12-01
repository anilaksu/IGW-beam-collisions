function d = refSweep(runDir)
%REFSWEEP  downward sum-frequency beam of a collision of configuration B
% Flux through the planes 1.5 <= z_c - z <= 2.1, where the forced response has decayed,
% normalized by alpha^2 P1 of the measured omega1 beam (alpha = A1, N = lambda_x = 1);
% detection limit from the upward flux far above the collision; direction on
% z = z_c - 1.8; tube-beam solution for the nominal and the measured beams.
M = readRunMeta(runDir);  b1 = M.beam(1);  b2 = M.beam(2);  k1 = b1.k;  k2 = b2.k;
ZS = 1.5:0.15:2.10001;
d.run = M.name;  d.phi = atan2(k2(2), k2(1))*180/pi;
[P1, s1, A1] = beamMeasure(M, fluxVector(M, 0), b1);
[P2, s2, A2] = beamMeasure(M, fluxVector(M, 1), b2);
[dn, up] = fluxProfile(M, 2, ZS);
noise = max(abs(up(ZS >= 1.79)));  eps = A1;
Tn = ttSecondaryFlux(k1, k2, b1.amp, b2.amp, b1.sigma, +1, 721);  Pn = ttTubePower(k1, b1.amp, b1.sigma);
Tm = ttSecondaryFlux(k1, k2, A1, A2, 0.5*(s1 + s2), +1, 721);
[mn, pk] = fluxDirection(M, 2, b1.xc(3) - 1.8);
[wd, wup] = wedgeRays(k1, k2, +1, M.f);  wd = wd(~wup);
d.P1 = P1;  d.P2 = P2;  d.P1_nom = Pn;  d.A1 = A1;  d.A2 = A2;  d.sigma1 = s1;  d.sigma2 = s2;  d.eps = eps;
d.F_dn = mean(dn);  d.F_dn_range = [min(dn), max(dn)];  d.F_up_max = max(abs(up));
d.noise = noise;  d.Fn_noise = noise/(eps^2*P1);  d.resolved = mean(dn) > 5*noise;
d.Fn_dns = mean(dn)/(eps^2*P1);
d.Fn_th_nominal = Tn.dn/(b1.amp^2*Pn);  d.Fn_th_measured = Tm.dn/(A1^2*P1);
d.psi_mean = mn;  d.psi_peak = pk;
d.psi_th = angle(sum(Tm.dFdn.*exp(1i*Tm.psi)))*180/pi;
if isempty(wd), d.psi_wedge = NaN; else, d.psi_wedge = wd(1); end
end
