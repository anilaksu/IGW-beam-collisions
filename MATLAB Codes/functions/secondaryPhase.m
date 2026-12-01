function [Th, Kd, s] = secondaryPhase(w1, w2, f, phi, freq, vdir)
%SECONDARYPHASE  carrier phase of the radiated secondary beams relative to the collision forcing
% Wide-beam limit of the Cauchy-integral solution: the secondary beam radiates
% along the ray K = s1 k1^ + freq s2 k2^ (s1, s2 > 0) of the cone D(K) = omega_H,
% and the phase of its vertical velocity relative to the carrier phase of the
% collision forcing (envelopes real, collision centre at the origin) is
%   Theta_w = arg( sigma_w^n(K) N_n ) + pi/2,
% N_n: complex amplitudes of the forcing components of the interacting pair,
% sigma_w^n: Cramer's-rule transfer coefficients, pi/2: residue of the
% outgoing pole.  Beam 1 upward along +x, beam 2 downward at horizontal angle
% phi; vdir = +1 (upward) or -1 (downward) secondary beam.  N = 1.
% Returns Theta_w (rad, in (-pi, pi]), the unit radiated wavevector Kd and s.
Th = [];  Kd = [];  s = [];
oH = w1 + freq*w2;  if ~(oH > f && oH < 1), return; end
t1 = thetaOf(w1, 1, f);  t2 = thetaOf(w2, 1, f);  tH = thetaOf(oH, 1, f);
e1 = [sin(t1), 0, -cos(t1)];  e2 = [sin(t2)*cos(phi), sin(t2)*sin(phi), cos(t2)];
if freq > 0, kind = 'sum'; else, kind = 'diff'; end
psi = wedgeAzimuths(w1, w2, 1, f, phi, kind, vdir);
if isempty(psi), return; end
Kd = [sin(tH)*cos(psi(1)), sin(tH)*sin(psi(1)), -vdir*cos(tH)];
s = [e1(:) freq*e2(:)]\Kd(:);
R = pairForcing(s(1)*e1, s(2)*e2, w1, w2, freq, f, 'cramer');   % R = -|K|^2 sigma_w^n N_n
Th = angle(-R) + pi/2;  Th = angle(exp(1i*Th));
end
