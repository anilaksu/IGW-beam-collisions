function e = phaseDirectCheck(w1, w2, f, phi, vdir)
%PHASEDIRECTCHECK  carrier phase of a secondary beam from a direct solution of the 5x5 system
% Independent check of Theta_w = Phi + pi/2 (secondaryPhase): the forcing of
% the interacting plane-wave pair is computed from the products of the
% mother-wave fields, the full rotating 5x5 system is inverted for every k_z
% with the causal frequency omega_s + i*eps, and the k_z-integral is
% evaluated numerically far from a Gaussian forcing profile.  Returns the
% phase difference (rad) between this solution and secondaryPhase.
[Th, Kd, s] = secondaryPhase(w1, w2, f, phi, +1, vdir);
om = w1 + w2;  t1 = thetaOf(w1, 1, f);  t2 = thetaOf(w2, 1, f);
k1 = s(1)*[sin(t1), 0, -cos(t1)];  k2 = s(2)*[sin(t2)*cos(phi), sin(t2)*sin(phi), cos(t2)];
[u1, v1, ~, r1] = sheetPolarization(k1, w1, f);  [u2, v2, ~, r2] = sheetPolarization(k2, w2, f);
U1 = [u1 v1 1];  U2 = [u2 v2 1];  s12 = 1i*sum(U1.*k2);  s21 = 1i*sum(U2.*k1);
Nn = [s12*U2(1) + s21*U1(1); s12*U2(2) + s21*U1(2); s12 + s21; s12*r2 + s21*r1];
sc = 10;  Kx = sc*Kd(1);  Ky = sc*Kd(2);  kz0 = sc*Kd(3);  sig = 1.2;  omc = om + 1e-4i;
kz = linspace(kz0 - 10/sig, kz0 + 10/sig, 20001);  W = zeros(size(kz));
for j = 1:numel(kz)
    A = [1i*Kx 1i*Ky 1i*kz(j) 0 0; -1i*omc -f 0 1i*Kx 0; f -1i*omc 0 1i*Ky 0; ...
         0 0 -1i*omc 1i*kz(j) 1; 0 0 -1 0 -1i*omc];
    x = A\(-[0; Nn]);  W(j) = x(3)*exp(-(kz(j) - kz0)^2*sig^2/2);
end
z = vdir*60*sig;
wz = trapz(kz, W.*exp(1i*kz*z));
e = abs(angle(wz*exp(-1i*kz0*z)*exp(-1i*Th)));
end
