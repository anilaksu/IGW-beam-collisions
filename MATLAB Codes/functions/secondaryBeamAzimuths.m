function psi = secondaryBeamAzimuths(w1, w2, N, f, phi, dir2, freq, vdir)
%SECONDARYBEAMAZIMUTHS  horizontal directions of the secondary beams from the geometric constraints
% horizontal directions psi (from the horizontal direction of beam 1) of the
% secondary beams of an oblique collision, from the geometric constraints:
% positive wavenumbers of both colliding plane waves, dispersion relation at
% omega1 + freq*omega2, radiation condition.  Beam 1 propagates upward; beam 2
% propagates in the same (dir2 = +1) or opposite (dir2 = -1) vertical
% direction; phi = horizontal angle between the beams; vdir = +1 (upward) or
% -1 (downward) radiated beams.  Internal frame: beam 1 downward along -x.
psi = [];
omS = w1 + freq*w2;
if ~(omS > f && omS < N) || w1 <= f || w2 <= f, return; end
c1 = cot(thetaOf(w1, N, f));  c2 = cot(thetaOf(w2, N, f));  cS = cot(thetaOf(omS, N, f));
side = -vdir;                          % internal frame is mirrored in z
a = c1*cos(phi) - dir2*c2;  b = -c1*sin(phi);  c0 = side*sin(phi)*cS;  Rr = hypot(a, b);
if abs(c0) > Rr, return; end
be = atan2(b, a);
cand = mod([-be + asin(-c0/Rr), -be + pi - asin(-c0/Rr)], 2*pi);
if freq > 0, lo = pi; hi = pi + phi; else, lo = phi; hi = pi; end
psiI = unique(cand(cand > lo + 1e-12 & cand < hi - 1e-12));
psi = psiI - pi;                      % rotate back: beam 1 along +x
end
