function [e, R] = causalTimeCheck(w1, w2, f, phi, vdir)
%CAUSALTIMECHECK  sign-convention check of the radiation condition by an initial-value solution
% The forcing of the interacting plane-wave pair (as in phaseDirectCheck), with a
% Gaussian vertical profile, is switched on at t = 0 in a fluid at rest,
%   r(t) = 1 - exp(-t/T),
% and the linear rotating Boussinesq equations (rows of Eq. FreqSystem with
% -i omega -> d/dt) are integrated exactly in time for every vertical
% wavenumber: no Fourier transform in time, no causal prescription
% omega_s + i0 and no choice of poles enter.  The field at z = +-60 sigma at
% the time tEnd is compared with the carrier phase Theta_w of the Cauchy
% residue (secondaryPhase).  Returns e, the phase difference (rad), and in R
%   R.dTh   phase difference (deg),
%   R.flux  sign of the vertical energy flux <p w> at z (+1 upward),
%   R.anti  phase difference (deg) with the anti-causal prescription omega_s - i0.
% N = rho0 = g = 1.
[Th, Kd, s] = secondaryPhase(w1, w2, f, phi, +1, vdir);
om = w1 + w2;  t1 = thetaOf(w1, 1, f);  t2 = thetaOf(w2, 1, f);
k1 = s(1)*[sin(t1), 0, -cos(t1)];  k2 = s(2)*[sin(t2)*cos(phi), sin(t2)*sin(phi), cos(t2)];
[u1, v1, ~, r1] = sheetPolarization(k1, w1, f);  [u2, v2, ~, r2] = sheetPolarization(k2, w2, f);
U1 = [u1 v1 1];  U2 = [u2 v2 1];  s12 = 1i*sum(U1.*k2);  s21 = 1i*sum(U2.*k1);
Nn = [s12*U2(1) + s21*U1(1); s12*U2(2) + s21*U1(2); s12 + s21; s12*r2 + s21*r1];
sc = 10;  Kx = sc*Kd(1);  Ky = sc*Kd(2);  kz0 = sc*Kd(3);  sig = 1.2;
z = vdir*60*sig;
[~, ~, cgz] = groupVelocity(1, f, Kx, Ky, kz0);  cgz = abs(cgz);
T = 20/om*2*pi;  tEnd = abs(z)/cgz + 12*T;                 % switch-on time and observation time
kz = linspace(kz0 - 10/sig, kz0 + 10/sig, 20001);
W = zeros(size(kz));  P = W;  lam = -1i*om;
for j = 1:numel(kz)
    k = [Kx Ky kz(j)];  Pk = eye(3) - k(:)*k/(k*k(:));        % pressure: projection on div u = 0
    B = [0 f 0 0; -f 0 0 0; 0 0 0 -1; 0 0 1 0];               % u_t = f v, v_t = -f u, w_t = -rho, rho_t = w
    A = blkdiag(Pk, 1)*B;  c = -blkdiag(Pk, 1)*Nn*exp(-(kz(j) - kz0)^2*sig^2/2);
    y = convolve(A, c, lam, tEnd) - convolve(A, c, lam - 1/T, tEnd);
    W(j) = y(3);                                                % pressure from k . (momentum equations):
    P(j) = -1i*(k*(B(1:3, :)*y - Nn(1:3)*exp(-(kz(j) - kz0)^2*sig^2/2)*exp(lam*tEnd)))/(k*k(:));
end
wz = trapz(kz, W.*exp(1i*kz*z));  pz = trapz(kz, P.*exp(1i*kz*z));
ph = angle(wz*exp(1i*om*tEnd)*exp(-1i*kz0*z));
e = abs(angle(exp(1i*(ph - Th))));
R.dTh = e*180/pi;  R.flux = sign(real(pz*conj(wz)));
% anti-causal prescription omega_s - i0: the residue of the other pole
R.anti = abs(angle(exp(1i*(ph - antiPhase(Nn, Kx, Ky, kz0, om, f, sig, z)))))*180/pi;
end

function y = convolve(A, c, lam, t)
% int_0^t expm(A (t - tau)) c exp(lam tau) dtau, from the exponential of the augmented matrix
E = expm([A c; zeros(1, size(A, 1)) lam]*t);  y = E(1:end - 1, end);
end

function th = antiPhase(Nn, Kx, Ky, kz0, om, f, sig, z)
% phase with the anti-causal frequency omega_s - i delta (direct inversion of Eq. FreqSystem)
omc = om - 1e-4i;  kz = linspace(kz0 - 10/sig, kz0 + 10/sig, 20001);  W = zeros(size(kz));
for j = 1:numel(kz)
    A = [1i*Kx 1i*Ky 1i*kz(j) 0 0; -1i*omc -f 0 1i*Kx 0; f -1i*omc 0 1i*Ky 0; ...
         0 0 -1i*omc 1i*kz(j) 1; 0 0 -1 0 -1i*omc];
    x = A\(-[0; Nn]);  W(j) = x(3)*exp(-(kz(j) - kz0)^2*sig^2/2);
end
th = angle(trapz(kz, W.*exp(1i*kz*z))*exp(-1i*kz0*z));
end
