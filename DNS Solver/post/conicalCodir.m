function d = conicalCodir(runDir, Rs)
%CONICALCODIR  conical difference-frequency waves of the co-directional collision
% The waves leave the collision region at only 11.5 deg above the horizontal, so their
% energy flux is measured through the vertical cylinders r = R around the vertical through
% x_c (above and below z_c separately); flux in the side lobes (|theta| = 93 +- 30 deg) and
% in the plane of the mother waves on R = 2.5; tube-beam solution for ideal and dispersed
% beams; fluxes normalized by alpha^2 P1 of the measured omega1 beam.
if nargin < 2, Rs = [1.5 2.0 2.5 3.0]; end
M = readRunMeta(runDir);  b1 = M.beam(1);  b2 = M.beam(2);  xc = b1.xc;  k1 = b1.k;  k2 = b2.k;
[P1, ~, A1] = beamMeasure(M, fluxVector(M, 0), b1);  P2 = beamMeasure(M, fluxVector(M, 1), b2);
I = {readHarmonic(M.dir, M, 'u', 3), readHarmonic(M.dir, M, 'v', 3), readHarmonic(M.dir, M, 'p', 3)};
Fo = zeros(size(Rs));  Fu = Fo;  Fl = Fo;  th = 2*pi*(0:143)/144;  ang = th*180/pi;  ang(th > pi) = ang(th > pi) - 360;
for i = 1:numel(Rs)
    [fl, ~, ZZ] = cylinderFlux(M, I, xc, Rs(i), 3);  upper = ZZ >= xc(3);
    Fo(i) = sum(fl(:));  Fu(i) = sum(fl(upper));  Fl(i) = sum(fl(~upper));
    if abs(Rs(i) - 2.5) < 1e-9
        prof = sum(fl, 2)/(2*pi/144);
        lobes = sum(sum(fl(abs(abs(ang) - 93) <= 30, :)));  plane = sum(sum(fl(abs(sin(th)) < 0.5, :)));
    end
end
T = ttSecondaryFlux(k1, k2, b1.amp, b2.amp, b1.sigma, -1, 721, 3000);  Pn = ttTubePower(k1, b1.amp, b1.sigma);
[B1, a1] = ttWidthMatrix(k1, b1.sigma, b1.distance);  [B2, a2] = ttWidthMatrix(k2, b2.sigma, b2.distance);
Td = ttSecondaryFluxGeneral(k1, k2, b1.amp*a1, b2.amp*a2, B1, B2, -1, 721, 3000);
nrm = A1^2*P1;  c = b1.amp^2*Pn;
d.run = M.name;  d.R = Rs;  d.F_out = Fo;  d.F_out_up = Fu;  d.F_out_dn = Fl;
d.Fn_thd_up = Td.up/c;  d.Fn_lobes = lobes/nrm;  d.Fn_plane = plane/nrm;  d.Fn_up = Fu/nrm;  d.Fn_dn = Fl/nrm;
d.Fn_th_up = T.up/c;  d.Fn_th_dn = T.dn/c;  d.P1_over_nominal = P1/Pn;  d.A1 = A1;  d.P2_over_P1 = P2/P1;
d.theta = ang;  d.dFdtheta = (prof/max(abs(prof))).';  d.psi_th = T.psi*180/pi;  d.dFdpsi_th = T.dFup/max(T.dFup);
end
