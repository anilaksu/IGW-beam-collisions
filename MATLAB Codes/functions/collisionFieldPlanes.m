function S = collisionFieldPlanes(k1, k2, A1, A2, sigma, shape, pm, zs, Lh, Lv, res, dw, f)
%COLLISIONFIELDPLANES  secondary vertical velocity of colliding tube beams on horizontal planes
% Complex amplitude W(x, y) of the vertical velocity at omega1 + pm*omega2, w = Re{W exp(-i omega t)},
% on the planes z = zs (relative to the collision point) of two ideal tube beams
% w_i = A_i g(r_perp,i) exp(i k_i.x) crossing at the origin (N = rho0 = g = 1, Coriolis parameter f,
% default 0).  Unlike the
% radiated spectrum of profileSecondary.m, which holds outside the collision region, the
% solution includes the forced response: the forcing of the vertical-velocity equation is
% computed on a grid (FFT in x, y with the carrier k1 + pm*k2 removed), and the equation
%   d^2W/dz^2 + m^2 W = -(A + dB/dz)/(omega^2 - f^2),   m = kappa ((N^2 - omega^2)/(omega^2 - f^2))^(1/2),
% is solved in z for every horizontal wavenumber with the outgoing Green function
%   G(z) = -i exp(-i m|z|)/(2 m (omega^2 - f^2))   (upward energy above, downward below, Appendix C),
% with B = omega k_h.N_h + i f (k_x N_v - k_y N_u) (the Coriolis term adds the vertical curl of the
% horizontal forcing),
% the z-derivative term being integrated by parts; on each cell of the vertical grid, the
% envelope of the forcing is taken as constant and the Green function and the vertical carrier
% are integrated exactly, which keeps the quadrature accurate for large m.  Far from the collision region, W reduces to
% the radiated spectrum of profileSecondary.m.
% Lh, Lv: half-extents of the forcing grid horizontally and vertically (default 9 and 3);
% res: grid points per sigma (default 6).
% dw: distances [d1 d2] of the wave makers from the collision point along the rays; each beam is
%     switched on across its wave maker as (1 + erf((s + d_i)/(2^(1/2) sigma)))/2, as in the simulations
%     (default []: beams of infinite length).
% f: Coriolis parameter in units of N (default 0; the mother waves then have the rotating
%    frequencies and polarizations of their wavevectors).
% Returns S.x, S.y (grid, relative to the collision point) and S.W(:, :, j) on z = zs(j).
% Compatible with MATLAB R2015a and Octave.
if nargin < 9 || isempty(Lh), Lh = 9; end
if nargin < 10 || isempty(Lv), Lv = 3; end
if nargin < 11 || isempty(res), res = 6; end
if nargin < 12, dw = []; end
if isempty(dw), dw = [Inf Inf]; end
if nargin < 13 || isempty(f), f = 0; end
E1 = profileEnvelope(k1, sigma, shape, [], 16);  E2 = profileEnvelope(k2, sigma, shape, [], 16);
w1 = omegaOf(k1, f);  w2 = omegaOf(k2, f);  om = w1 + pm*w2;
if pm > 0, cj = @(z) z; else, cj = @(z) conj(z); end
kc = k1 + pm*k2;  kk2 = pm*k2;
[u1, v1, ~, r1] = sheetPolarization(k1, w1, f);  [u2, v2, ~, r2] = sheetPolarization(k2, w2, f);
U1 = [u1 v1 1];  U2 = cj([u2 v2 1]);  q1 = [u1 v1 1 r1];  q2 = cj([u2 v2 1 r2]);
n = 2*ceil(Lh*res/sigma);  x = linspace(-Lh, Lh, n + 1);  x = x(1:end - 1);  dx = x(2) - x(1);
nz = 2*ceil(Lv*res/sigma) + 1;  zf = linspace(-Lv, Lv, nz);  dz = zf(2) - zf(1);
[X, Y] = ndgrid(x, x);  nf = 2*n;                          % zero padding against wrap-around
qv = 2*pi/(nf*dx)*[0:nf/2 - 1, -nf/2:-1];  [QX, QY] = ndgrid(qv, qv);
shift = exp(-1i*(QX + QY)*x(1))*dx^2;
KX = QX + kc(1);  KY = QY + kc(2);  kap = hypot(KX, KY);
m = kap*sqrt((1 - om^2)/(om^2 - f^2));                     % vertical wavenumber of the free wave
Gc = -1i./(2*m*(om^2 - f^2));  Gc(kap == 0) = 0;
W = zeros(nf, nf, numel(zs));
for zp = zf
    P = [X(:), Y(:), zp*ones(numel(X), 1)];
    [g1, d1] = tubeAt(E1, P, shape, sigma, dw(1));  [g2, d2] = tubeAt(E2, P, shape, sigma, dw(2));
    g2 = cj(g2);  d2 = cj(d2);
    G = reshape(g1.*g2, n, n);  H12 = reshape(g1.*(d2*U1.'), n, n);  H21 = reshape(g2.*(d1*U2.'), n, n);
    Fg = fft2(G, nf, nf).*shift;  F12 = fft2(H12, nf, nf).*shift;  F21 = fft2(H21, nf, nf).*shift;
    s12 = A1*cj(A2)*(1i*sum(U1.*kk2)*Fg + F12);  s21 = A1*cj(A2)*(1i*sum(U2.*k1)*Fg + F21);
    Nh = @(j) 0.5*(q2(j)*s12 + q1(j)*s21)*exp(1i*kc(3)*zp);
    A = -1i*om*kap.^2.*Nh(3) - kap.^2.*Nh(4);  B = om*(KX.*Nh(1) + KY.*Nh(2)) + 1i*f*(KX.*Nh(2) - KY.*Nh(1));
    for j = 1:numel(zs)                            % exact integral over the cell of the level zp
        u0 = -dz/2;  u1 = dz/2;  uz = zs(j) - zp;      % u = z' - zp; below the plane: u < uz
        Ib = cellInt(m + kc(3), u0, min(max(uz, u0), u1)).*exp(-1i*m*(zs(j) - zp));
        Ia = cellInt(kc(3) - m, min(max(uz, u0), u1), u1).*exp(-1i*m*(zp - zs(j)));
        W(:, :, j) = W(:, :, j) + Gc.*(A.*(Ib + Ia) - 1i*m.*B.*(Ib - Ia));
    end
end
S.x = x;  S.y = x;  S.z = zs;  S.W = zeros(n, n, numel(zs));   % the grid of the forcing, |x|, |y| < Lh
car = exp(1i*(kc(1)*X + kc(2)*Y));
for j = 1:numel(zs)
    Wj = ifft2(W(:, :, j).*exp(1i*(QX + QY)*x(1)))/dx^2;
    S.W(:, :, j) = Wj(1:n, 1:n).*car;
end
end

function I = cellInt(q, a, b)
% int_a^b exp(i q u) du, elementwise in q
I = (exp(1i*q*b) - exp(1i*q*a))./(1i*q);  sm = abs(q*(b - a)) < 1e-8;
I(sm) = (b - a)*exp(1i*q(sm)*(a + b)/2);
end

function w = omegaOf(k, f)
w = sqrt((k(1)^2 + k(2)^2 + f^2*k(3)^2)/sum(k.^2));
end

function [g, gr] = tubeAt(E, P, shape, sigma, d)
% profile g(r_perp) of a tube switched on behind its wave maker at s = -d, and its gradient
s = P*E.xi(:);  Rp = P - s*E.xi(:).';  r = sqrt(sum(Rp.^2, 2));
[g, h] = transverseProfile(shape, r, sigma);  gr = bsxfun(@times, -h.*g, Rp);
if isfinite(d)
    T = 0.5*(1 + erf((s + d)/(sqrt(2)*sigma)));  dT = exp(-(s + d).^2/(2*sigma^2))/(sqrt(2*pi)*sigma);
    gr = bsxfun(@times, T, gr) + (g.*dT)*E.xi(:).';  g = g.*T;
end
end
