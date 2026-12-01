function S = conicalFlux(w1, w2, phiObl, ks, pm, npsi, up2, nkap, kfac)
%CONICALFLUX  energy flux radiated by two colliding Gaussian tube beams (spectral, f = 0)
% Exact spectrum of the forcing of the non-rotating vertical-velocity
% equation (Appendix D) for two Gaussian tube beams: with G = A1 A2 the
% Gaussian product envelope, G^(K) = c exp(-sigma^2 q'M^-1 q/2), q = K - k_pm,
% and the envelope gradients enter through x G -> -i sigma^2 M^-1 q G^.
% Mother waves: omega1/N = w1 (upward), omega2/N = w2 (downward, or upward
% if up2 = true), equal
% energy flux, horizontal angle phiObl, beam width kappa*sigma = ks;
% pm = +1 (sum) or -1 (difference).  Radiated flux of the upward (S.up) and
% downward (S.dn) waves, normalized by eps^2 times the flux of either mother
% wave, eps = U0/(N lambda_x), and its azimuthal distribution dF/dpsi, psi
% measured from the horizontal direction of the omega1 beam.  Optional: npsi
% azimuthal and nkap radial quadrature points, spectral cut-off kfac/sigma
% (used for the convergence tests of main.m).
if nargin < 6 || isempty(npsi), npsi = 721; end
if nargin < 7, up2 = false; end
if nargin < 8 || isempty(nkap), nkap = 2000; end      % radial quadrature points
if nargin < 9 || isempty(kfac), kfac = 14; end         % spectral cut-off |K - k_c| < kfac/sigma
D = dimensionalSetup(w1*0.01, w2*0.01, phiObl, false, 0, ks);
B1 = D.B1;  B2 = D.B2;
if up2                                      % omega2 beam propagating upward
    k2u = [B2.k(1), B2.k(2), -B2.k(3)];
    [cx, cy, cz] = groupVelocity(D.N, D.f, k2u(1), k2u(2), k2u(3));
    B2 = envelopeProfile(D.sigma, D.omega2, D.f, D.N, D.rho0, D.g, k2u, [cx cy cz], D.xc, B2.A0);
end
N = D.N;  sg = D.sigma;  om = D.omega1 + pm*D.omega2;
if pm > 0, cj = @(a) a; else, cj = @(a) conj(a); end
k1 = B1.k(:);  k2 = pm*B2.k(:);  kc = k1 + k2;
S.kapC = hypot(kc(1), kc(2))/D.kH;        % horizontal carrier wavenumber / kappa (0: conical)
P1 = eye(3) - B1.xi(:)*B1.xi(:).';  P2 = eye(3) - B2.xi(:)*B2.xi(:).';  M = P1 + P2;  Mi = inv(M);
c0 = abs(B1.A0)*abs(B2.A0)*(2*pi)^1.5*sg^3/sqrt(det(M));
u1 = [B1.pu; B1.pv; 1];  u2 = cj([B2.pu; B2.pv; 1]);
q1 = [B1.pu, B1.pv, 1, B1.pr];  q2 = cj([B2.pu, B2.pv, 1, B2.pr]);
thS = asin(om/N);  cotS = cot(thS);
km = norm(kc) + kfac/sg;  kap = linspace(km/(2*nkap), km, nkap);
S.psi = linspace(-pi, pi, npsi);  dk = kap(2) - kap(1);
e = struct('up', zeros(size(S.psi)), 'dn', zeros(size(S.psi)));  ph = e;  mx = e;
for side = [+1, -1]                         % +1: upward (K_z = -a), -1: downward
    for j = 1:numel(S.psi)
        Kx = kap*sin(S.psi(j));  Ky = kap*cos(S.psi(j));  Kz = -side*kap*cotS;
        q = bsxfun(@minus, [Kx; Ky; Kz], kc);       % R2015a: no implicit expansion
        Gh = c0*exp(-0.5*sg^2*sum(q.*(Mi*q), 1));
        s12 = 1i*Gh.*(u1.'*k2 + u1.'*P2*Mi*q);      % S12^ = i G^ u1.(k2 + P2 M^-1 q)
        s21 = 1i*Gh.*(u2.'*k1 + u2.'*P1*Mi*q);
        Nh = @(n) 0.5*(q2(n)*s12 + q1(n)*s21);
        R = -1i*om*kap.^2.*Nh(3) + 1i*om*Kz.*(Kx.*Nh(1) + Ky.*Nh(2)) - (D.g/D.rho0)*kap.^2.*Nh(4);
        W = -1i./(N^2*kap*sin(2*thS)).*R;
        [~, ~, p] = igwPolarization(Kx, Ky, Kz, om, N, 0, D.rho0, D.g, W);
        dF = side*0.5*real(conj(W).*p).*kap/(4*pi^2);      % flux per d kappa d psi
        if side > 0, e.up(j) = sum(dF)*dk; else, e.dn(j) = sum(dF)*dk; end
        [mW, iW] = max(abs(W));
        if side > 0, ph.up(j) = angle(W(iW)); mx.up(j) = mW; else, ph.dn(j) = angle(W(iW)); mx.dn(j) = mW; end
    end
end
nrm = beamPower(B1, N, D.g, D.rho0)*(D.U0*D.kH/(2*pi*N))^2;
S.dFup = e.up/nrm;  S.dFdn = e.dn/nrm;  dp = S.psi(2) - S.psi(1);
S.up = sum(S.dFup(1:end-1))*dp;  S.dn = sum(S.dFdn(1:end-1))*dp;
[~, j] = max(mx.up);  S.phaseUp = ph.up(j);  S.psiUp = S.psi(j);     % phase of w at the spectral peak
[~, j] = max(mx.dn);  S.phaseDn = ph.dn(j);  S.psiDn = S.psi(j);
end
