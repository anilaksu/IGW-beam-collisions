function R = profileSecondaryRot(k1, k2, A1, A2, sigma, shape, pm, f, res, nmax, Lfac)
%PROFILESECONDARYROT  secondary waves of colliding tube beams with an arbitrary profile, with rotation
% Rotating counterpart of profileSecondary for ideal tubes (no lateral dispersion): the
% envelope-product spectrum of the collision region is computed on a grid as in
% profileSecondary, the forcing components N_n are built from the rotating polarizations of
% the mother waves, and the radiated waves on the rotating dispersion cone
% K_z = -+ kappa ((N^2 - om^2)/(om^2 - f^2))^(1/2) follow from the residue of the causal pole,
% W = i sigma_w^n N_n/(2 om |Cg_z|), as in ttSecondaryFluxRot (Appendix C).  For Gaussian
% tubes it reproduces ttSecondaryFluxRot to the accuracy of the grids; for f = 0 it reduces
% to profileSecondary.
%
% Description of profileSecondary:
% Upward and downward energy flux at omega1 + pm*omega2 of two beams
% w_i = A_i g_i exp(i k_i.x) crossing at the origin (f = 0, N = rho0 = g = 1),
% with the transverse profile shape dispersed over the distance d (d = []: ideal
% tubes; profileEnvelope).  The forcing of the vertical-velocity equation is the
% product of the beams; its spectrum is computed on a grid of the collision region
% with the carrier k1 + pm*k2 removed (FFT in x, y and a direct sum in z at the
% wavenumbers of the dispersion cone), and the radiated waves follow from the
% residues of Appendix D.  For Gaussian profiles, the result reproduces the closed-
% form spectrum (conicalFlux) to the accuracy of the grids.  Returns R.up, R.dn and
% the flux-weighted horizontal directions R.psiUp, R.psiDn (rad, from the omega1 beam),
% and the radiated spectra R.specUp, R.specDn (fields K, W, wgt).
d = [];
if nargin < 9, res = 8; end
if nargin < 10, nmax = 200; end
if nargin < 11, Lfac = 7; end                  % half-width of the grid in units of the beam width
if isempty(d), ne = 16; else, ne = 1024; end                % ideal tubes need only the beam frames
E1 = profileEnvelope(k1, sigma, shape, d, ne);  E2 = profileEnvelope(k2, sigma, shape, d, ne);
w1 = omegaOf(k1, f);  w2 = omegaOf(k2, f);  om = w1 + pm*w2;
R = struct('up', NaN, 'dn', NaN);  if ~(om > f && om < 1), return; end
if pm > 0, cj = @(z) z; else, cj = @(z) conj(z); end
kc = k1 + pm*k2;  kk2 = pm*k2;
[u1, v1, ~, r1] = sheetPolarization(k1, w1, f);  [u2, v2, ~, r2] = sheetPolarization(k2, w2, f);
U1 = [u1 v1 1];  U2 = cj([u2 v2 1]);  q1 = [u1 v1 1 r1];  q2 = cj([u2 v2 1 r2]);
sg = norm(cross(E1.xi, E2.xi));  wmax = max(E1.width, E2.width);
L = min(Lfac*wmax/max(sg, 0.25), 0.9*min(E1.L, E2.L)/max(sg, 0.25));  L = max(L, Lfac*wmax);
n = min(nmax, ceil(2*L*res/sigma));  x = linspace(-L, L, n);  dx = x(2) - x(1);
[X, Y] = ndgrid(x, x);  nf = 3*n;
qv = 2*pi/(nf*dx)*[0:ceil(nf/2) - 1, -floor(nf/2):-1];  [QX, QY] = ndgrid(qv, qv);
shift = exp(-1i*(QX + QY)*x(1))*dx^2;
KX = QX + kc(1);  KY = QY + kc(2);  kap = hypot(KX, KY);
cotS = sqrt((1 - om^2)/(om^2 - f^2));
Gh = zeros(nf, nf, 2);  S12 = Gh;  S21 = Gh;  sides = [1 -1];
for z = x
    P = [X(:), Y(:), z*ones(numel(X), 1)];
    if isempty(d)                          % ideal tubes: profile and gradient in closed form
        [g1, d1] = tubeAt(E1, P, shape, sigma);  [g2, d2] = tubeAt(E2, P, shape, sigma);
    else
        [g1, d1] = envAt(E1, P);  [g2, d2] = envAt(E2, P);
    end
    g2 = cj(g2);  d2 = cj(d2);
    G = reshape(g1.*g2, n, n);  H12 = reshape(g1.*(d2*U1.'), n, n);  H21 = reshape(g2.*(d1*U2.'), n, n);
    Fg = fft2(G, nf, nf).*shift;  F12 = fft2(H12, nf, nf).*shift;  F21 = fft2(H21, nf, nf).*shift;
    for j = 1:2
        e = exp(-1i*(-sides(j)*kap*cotS - kc(3))*z)*dx;
        Gh(:, :, j) = Gh(:, :, j) + Fg.*e;  S12(:, :, j) = S12(:, :, j) + F12.*e;  S21(:, :, j) = S21(:, :, j) + F21.*e;
    end
end
dK = (qv(2) - qv(1))^2;  psi1 = atan2(k1(2), k1(1));  names = {'up', 'dn'};
for j = 1:2
    Kz = -sides(j)*kap*cotS;
    s12 = A1*cj(A2)*(1i*sum(U1.*kk2)*Gh(:, :, j) + S12(:, :, j));
    s21 = A1*cj(A2)*(1i*sum(U2.*k1)*Gh(:, :, j) + S21(:, :, j));
    Nh = @(m) 0.5*(q2(m)*s12 + q1(m)*s21);
    K2 = kap.^2 + Kz.^2;
    Sw = (-Kz.*(f*KY + 1i*KX*om)./K2).*Nh(1) + (Kz.*(f*KX - 1i*KY*om)./K2).*Nh(2) ...
        + (1i*om*kap.^2./K2).*Nh(3) + (kap.^2./K2).*Nh(4);
    cgz = abs(Kz.*kap.^2*(1 - f^2)./(om*K2.^2));
    W = 1i*Sw./(2*om*cgz);  W(kap == 0) = 0;
    p = (om^2 - 1)./(om*Kz).*W;  p(kap == 0) = 0;
    dF = sides(j)*0.5*real(conj(W).*p)/(4*pi^2)*dK;
    R.(names{j}) = sum(dF(:));
    wgt = max(dF, 0);
    R.(['psi' upper(names{j}(1)) names{j}(2)]) = angle(sum(wgt(:).*exp(1i*(atan2(KY(:), KX(:)) - psi1))));
    % radiated spectrum carrying 99.99% of |W|^2: w = Re{exp(-i om t) sum W wgt exp(i K.x)}
    e = abs(W(:)).^2;  [es, o] = sort(e, 'descend');  c = cumsum(es)/sum(es);  sel = o(1:find(c >= 0.9999, 1));
    R.(['spec' upper(names{j}(1)) names{j}(2)]) = struct('K', [KX(sel).'; KY(sel).'; Kz(sel).'], 'W', W(sel).', ...
        'wgt', dK/(4*pi^2)*ones(1, numel(sel)));
end
end

function w = omegaOf(k, f)
w = sqrt((k(1)^2 + k(2)^2 + f^2*k(3)^2)/sum(k.^2));
end

function [g, gr] = tubeAt(E, P, shape, sigma)
% profile g(r_perp) of an ideal tube and its gradient -h g r_perp (transverseProfile)
s = P*E.xi(:);  Rp = P - s*E.xi(:).';  r = sqrt(sum(Rp.^2, 2));
[g, h] = transverseProfile(shape, r, sigma);  gr = bsxfun(@times, -h.*g, Rp);
end

function [g, gr] = envAt(E, P)
% envelope and its gradient at the points P (relative to the collision point), linear interpolation
pe = P*E.eta.';  pz = P*E.zeta.';
ip = @(A) interp2(E.s, E.s, real(A), pz, pe, 'linear', 0) + 1i*interp2(E.s, E.s, imag(A), pz, pe, 'linear', 0);
g = ip(E.g);  ge = ip(E.ge);  gz = ip(E.gz);
gr = ge*E.eta + gz*E.zeta;
end
