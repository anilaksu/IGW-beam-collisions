function E = energyBudgetCheck(w1, w2, f, phi, ks, pm, up2)
%ENERGYBUDGETCHECK  mean power of the collision forcing vs radiated energy flux
% Energy budget of the secondary waves (section V F): the mean power injected
% by the momentum and density forcing,
%   P_in = -1/2 Re int (U.N_u^* + R N_rho^*) dx,   (N = rho0 = g = 1)
% with U, R the response of Eq. (51) to the forcing at om = w1 + pm*w2 + i0,
% must equal the energy flux radiated upward and downward, since the Coriolis
% force does no work.  The forcing is that of the carriers of two Gaussian
% tube beams with rotation f (omega1/N = w1 upward, omega2/N = w2 downward,
% or upward if up2, horizontal angle phi, kappa sigma = ks), with the
% Gaussian spectrum of Eq. (B3).  P_in is computed from all transfer
% coefficients sigma_q^n (transferCoefficients), the flux from the vertical
% velocity and the polarization relation of the pressure.  Returns the
% powers and fluxes of the upward and downward waves, their relative
% differences, and the largest relative anti-Hermitian residual
% |S + S^H|/|S| of the 4x4 transfer matrix at random wavevectors off the
% dispersion surface, for which the non-radiating response does no mean work.
if nargin < 7, up2 = false; end
om = w1 + pm*w2;  sig = ks;                      % kappa = 1
kz = @(w) sqrt((1 - w^2)/(w^2 - f^2));
k1 = [1, 0, -kz(w1)];  k2 = [cos(phi), sin(phi), kz(w2)*(1 - 2*up2)];
[c1x, c1y, c1z] = groupVelocity(1, f, k1(1), k1(2), k1(3));  [c2x, c2y, c2z] = groupVelocity(1, f, k2(1), k2(2), k2(3));
x1 = [c1x c1y c1z]/norm([c1x c1y c1z]);  x2 = [c2x c2y c2z]/norm([c2x c2y c2z]);
M = 2*eye(3) - x1(:)*x1 - x2(:)*x2;  Mi = inv(M);
[u1, v1, ~, r1] = sheetPolarization(k1, w1, f);  [u2, v2, ~, r2] = sheetPolarization(k2, w2, f);
U1 = [u1 v1 1];  U2 = [u2 v2 1];  kk2 = k2;
if pm < 0, U2 = conj(U2); r2 = conj(r2); kk2 = -k2; end
s12 = 1i*sum(U1.*kk2);  s21 = 1i*sum(U2.*k1);
Nn = 0.5*[s12*U2(1) + s21*U1(1); s12*U2(2) + s21*U1(2); s12 + s21; s12*r2 + s21*r1];
kc = k1 + kk2;  tH = asin(sqrt((om^2 - f^2)/(1 - f^2)));  cotH = cot(tH);
nk = 800;  np = 480;  kmax = norm(kc(1:2)) + 14/sig;
kap = linspace(kmax/nk, kmax, nk);  dk = kap(2) - kap(1);  psi = 2*pi*(0:np-1)/np;  dp = 2*pi/np;
names = {'up', 'dn'};
for sd = 1:2
    sgn = 3 - 2*sd;                                % +1: upward waves (k_z = -m), -1: downward
    Pin = 0;  Fl = 0;
    [KA, PS] = ndgrid(kap, psi);
    Kx = KA(:).*cos(PS(:));  Ky = KA(:).*sin(PS(:));  Kz = -sgn*KA(:)*cotH;
    Q = [Kx - kc(1), Ky - kc(2), Kz - kc(3)];
    G = (2*pi)^1.5*sig^3/sqrt(det(M))*exp(-0.5*sig^2*sum((Q*Mi).*Q, 2));
    idx = find(G > 1e-14*max(G)).';
    for i = idx
        K = [Kx(i), Ky(i), Kz(i)];
        S = transferCoefficients(K, om, f);  Nh = G(i)*Nn;
        [~, ~, cgz] = groupVelocity(1, f, K(1), K(2), K(3));
        A = Nh'*(S([1 2 3 5], :)*Nh);           % N^H S N, energy metric = identity
        Pin = Pin + pi/2*(2*pi)^-3*imag(A)/(2*om*abs(cgz))*KA(i);
        Wt = 1i*(S(3, :)*Nh)/(2*om*abs(cgz));     % radiated vertical velocity
        Pp = (om^2 - 1)/(om*K(3));                % pressure per unit w
        Fl = Fl + sgn*0.5*(2*pi)^-2*real(Pp)*abs(Wt)^2*KA(i);
    end
    E.(['Pin_' names{sd}]) = Pin*dk*dp;  E.(['F_' names{sd}]) = Fl*dk*dp;
    E.(['rel_' names{sd}]) = abs(Pin - Fl)/max(abs(Fl), realmin);
end
% anti-Hermitian property of the transfer matrix off the dispersion surface
randn('seed', 1);  E.antiHermitian = 0;
for t = 1:200
    K = randn(1, 3);  S = transferCoefficients(K, om, f);  S4 = S([1 2 3 5], :);
    E.antiHermitian = max(E.antiHermitian, norm(S4 + S4')/norm(S4));
end
end
