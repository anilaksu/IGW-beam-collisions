function d = raySamples(runDir, key, S)
%RAYSAMPLES  energy flux of a secondary beam at several distances s along its ray
% (in the form of the viscous solutions at several distances of Aksu, Phys. Fluids 29,
% 096603, 2017, Fig. 10), without correction for the viscous decay: through the plane
% z_c - z = s sin(theta_s) (key 'A', 'B': downward sum-frequency beams) or the cylinder
% R = s cos(theta_d) (key 'dif_up', 'dif_dn'); normalized by alpha^2 P1 of the measured
% omega1 beam.  Also returns the viscous decay rate per unit length along the ray.
if nargin < 3, S = [0.5 1.0 1.5 2.0 2.5]; end
M = readRunMeta(runDir);  b1 = M.beam(1);  b2 = M.beam(2);  xc = b1.xc;
[P1, ~, A1] = beamMeasure(M, fluxVector(M, 0), b1);  nrm = A1^2*P1;
F = zeros(size(S));
if any(strcmp(key, {'A', 'B'}))
    [a, th] = viscousDecay(M, b1.k, b2.k, +1, 'dn');
    for i = 1:numel(S), q = planeFlux(M, 2, xc(3) - S(i)*sin(th));  F(i) = -sum(q(:))*M.dA/nrm; end
else
    side = key(5:6);  [a, th] = viscousDecay(M, b1.k, b2.k, -1, side);
    I = {readHarmonic(M.dir, M, 'u', 3), readHarmonic(M.dir, M, 'v', 3), readHarmonic(M.dir, M, 'p', 3)};
    for i = 1:numel(S), fl = cylinderFlux(M, I, xc, S(i)*cos(th), 3);  F(i) = sum(fl(:))/nrm; end
end
d.run = M.name;  d.phi = round(atan2(b2.k(2), b2.k(1))*180/pi);  d.s = S;  d.Fn = F;  d.decay_rate = a;  d.theta = th*180/pi;
end
