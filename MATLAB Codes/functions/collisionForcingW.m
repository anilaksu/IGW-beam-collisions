function R = collisionForcingW(B1, B2, x, y, z, omega1, omega2, N, rho0, g, pm)
%COLLISIONFORCINGW  forcing of the non-rotating vertical-velocity equation by two colliding beams
% complex amplitude R of the forcing of the vertical-velocity equation of
% the manuscript's Appendix D (no background rotation, f = 0):
%  (d_tt Lap + N^2 Lap_H) w = -d_t Lap_H(u.grad w) + d_t d_z div_H(u.grad u_H)
%                             + (g/rho0) Lap_H(u.grad rho)
% at omega1 + pm*omega2; the beams B1, B2 must be built with f = 0.
% Primary gradients are exact, outer derivatives spectral.
[X, Y, Z] = ndgrid(x, y, z);
F1 = evalBeam(B1, X, Y, Z, true);  F2 = evalBeam(B2, X, Y, Z, true);
clear X Y Z
if pm > 0, cj = @(a) a; else, cj = @(a) conj(a); end
S12 = F1.W.*(B1.pu*cj(F2.Ax) + B1.pv*cj(F2.Ay) + cj(F2.Az));
S21 = cj(F2.W).*(cj(B2.pu)*F1.Ax + cj(B2.pv)*F1.Ay + F1.Az);
clear F1 F2
Nq = @(q1, q2) 0.5*(cj(q2)*S12 + q1*S21);
Nu = Nq(B1.pu, B2.pu);  Nv = Nq(B1.pv, B2.pv);  Nw = Nq(1, 1);  Nr = Nq(B1.pr, B2.pr);
kx = fftk(x);  ky = fftk(y);  kz = fftk(z);
Dx = @(F) specD(F, kx, 1);  Dy = @(F) specD(F, ky, 2);  Dz = @(F) specD(F, kz, 3);
LapH = @(F) Dx(Dx(F)) + Dy(Dy(F));
om = omega1 + pm*omega2;
R = 1i*om*LapH(Nw) - 1i*om*Dz(Dx(Nu) + Dy(Nv)) + (g/rho0)*LapH(Nr);
end

function k = fftk(x)
n = numel(x);  dx = x(2) - x(1);  k = 2*pi/(n*dx)*[0:ceil(n/2)-1, -floor(n/2):-1];
end

function D = specD(F, k, dim)
sz = ones(1, 3);  sz(dim) = numel(k);
D = ifft(bsxfun(@times, reshape(1i*k, sz), fft(F, [], dim)), [], dim);
end
