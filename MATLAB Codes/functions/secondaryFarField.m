function S = secondaryFarField(x, y, z, R, omS, N, rho0, g, pad)
%SECONDARYFARFIELD  radiated spectral amplitudes of the vertical-velocity solution
% radiated spectral amplitudes of the non-rotating vertical-velocity
% solution (manuscript Appendix D, f = 0):
%   W_up = C int R~ e^{+i a z'} dz',  W_dn = C int R~ e^{-i a z'} dz',
%   C = -i/(N^2 kappa sin 2theta),  a = kappa cot(theta),  sin(theta) = omS/N
nx = pad*numel(x);  ny = pad*numel(y);  dx = x(2) - x(1);  dy = y(2) - y(1);  dz = z(2) - z(1);
[KX, KY] = ndgrid(2*pi/(nx*dx)*[0:ceil(nx/2)-1, -floor(nx/2):-1], 2*pi/(ny*dy)*[0:ceil(ny/2)-1, -floor(ny/2):-1]);
kap = hypot(KX, KY);  cotT = sqrt((N^2 - omS^2)/omS^2);  thS = acot(cotT);  a = kap*cotT;
Cf = -1i./(N^2*kap*sin(2*thS));  Cf(kap == 0) = 0;
Iu = zeros(nx, ny);  Id = Iu;
for n = 1:numel(z)
    wq = dz*(1 - 0.5*(n == 1 || n == numel(z)));
    Rt = fft2(R(:, :, n), nx, ny);
    Iu = Iu + wq*Rt.*exp(1i*a*z(n));  Id = Id + wq*Rt.*exp(-1i*a*z(n));
end
S.Wup = Cf.*Iu;  S.Wdn = Cf.*Id;  S.KX = KX;  S.KY = KY;  S.a = a;
S.x1 = x(1);  S.y1 = y(1);  S.nx = nx;  S.ny = ny;
area = nx*dx*ny*dy;
[~, ~, pu] = igwPolarization(KX, KY, -a, omS, N, 0, rho0, g, S.Wup);
[~, ~, pd] = igwPolarization(KX, KY,  a, omS, N, 0, rho0, g, S.Wdn);
S.fluxUp = 0.5*real(sum(sum(conj(S.Wup).*pu)))*area/(nx*ny)^2;
S.fluxDn = 0.5*real(sum(sum(conj(S.Wdn).*pd)))*area/(nx*ny)^2;
end
