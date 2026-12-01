function [P, sig, A] = beamMeasure(M, F, b, s0, ds, rmax)
%BEAMMEASURE  power, effective Gaussian width and amplitude of a mother wave
% Energy flux through a slab of thickness ds normal to the ray of the beam b, centred
% s0 before the collision point and limited to r_perp <= rmax; the width is the
% flux-weighted <r_perp^2>^(1/2) (exp(-r^2/sigma^2) flux profile), and the vertical-
% velocity amplitude of the Gaussian tube beam of that width with the measured power.
if nargin < 4, s0 = -0.6; end
if nargin < 5, ds = 0.4; end
if nargin < 6, rmax = 2.5; end
ch = b.cg/norm(b.cg);  xc = b.xc;
[X, Y, Z] = ndgrid(M.x - xc(1), M.y - xc(2), M.z - xc(3));
s = X*ch(1) + Y*ch(2) + Z*ch(3);  rp2 = X.^2 + Y.^2 + Z.^2 - s.^2;
sel = abs(s - s0) <= 0.5*ds & rp2 <= rmax^2;
W = bsxfun(@times, ones(M.Nx, M.Ny), reshape(M.wz, 1, 1, []))*M.dA;
Fn = (F{1}*ch(1) + F{2}*ch(2) + F{3}*ch(3)).*W.*sel;
P = sum(Fn(:))/ds;
sig = sqrt(sum(Fn(:).*rp2(:))/sum(Fn(:)));
A = sqrt(P/ttTubePower(b.k, 1, sig));
end
