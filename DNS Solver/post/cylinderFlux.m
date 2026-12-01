function [fl, TH, ZZ] = cylinderFlux(M, I, xc, R, ifreq, nth)
%CYLINDERFLUX  radial energy flux of a harmonic through the vertical cylinder r = R
% around the vertical through xc, between the sponge layers (dz = 0.03), from u, v, p
% interpolated by local RBF (I: interpolation fields {U, V, P}).  fl(ith, iz) is the
% flux through each surface element (R dtheta dz included).
if nargin < 6, nth = 144; end
sz = M.input.sponge_z;  zz = (min(M.z) + sz):0.03:(max(M.z) - sz + 1e-9);  dz = zz(2) - zz(1);
th = 2*pi*(0:nth - 1)/nth;  [TH, ZZ] = ndgrid(th, zz);
P = [xc(1) + R*cos(TH(:)), xc(2) + R*sin(TH(:)), ZZ(:)];
o = rbfInterp(M, I, P);
ur = o{1}.*cos(TH(:)) + o{2}.*sin(TH(:));
fl = reshape(0.5*real(o{3}.*conj(ur)), size(TH))*R*(2*pi/nth)*dz;
end
