function [psiI, dF, thS] = constraintRoots(w1, w2, N, f, phi, dir2, freq, side)
%CONSTRAINTROOTS  roots of the geometric constraints (internal frame) and derivative
% same roots in the internal frame, with the derivative needed by the
% radiated-beam amplitude (1/|dF/dpsi|)
psiI = [];  dF = [];  thS = NaN;
omS = w1 + freq*w2;
if ~(omS > f && omS < N) || w1 <= f || w2 <= f, return; end
c1 = cot(thetaOf(w1, N, f));  c2 = cot(thetaOf(w2, N, f));  thS = thetaOf(omS, N, f);  cS = cot(thS);
a = c1*cos(phi) - dir2*c2;  b = -c1*sin(phi);  c0 = side*sin(phi)*cS;  Rr = hypot(a, b);
if abs(c0) > Rr, return; end
be = atan2(b, a);
cand = mod([-be + asin(-c0/Rr), -be + pi - asin(-c0/Rr)], 2*pi);
if freq > 0, lo = pi; hi = pi + phi; else, lo = phi; hi = pi; end
psiI = unique(cand(cand > lo + 1e-12 & cand < hi - 1e-12));
dF = c1*cos(psiI - phi) - dir2*c2*cos(psiI);
end
