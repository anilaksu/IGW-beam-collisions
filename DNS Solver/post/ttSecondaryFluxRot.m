function [T, S] = ttSecondaryFluxRot(k1, k2, A1, A2, B1, B2, pm, f, npsi, nkap, kfac)
%TTSECONDARYFLUXROT  secondary flux of two colliding beams with background rotation
% Generalizes ttSecondaryFluxGeneral to f ~= 0 (N = rho0 = g = 1).  Beam envelopes
% exp(-x'B_i x/2) with (complex, symmetric) inverse-width matrices B_i, w amplitudes A_i,
% carrier wavevectors k_i; pm = +1 (sum) or -1 (difference frequency).  The forcing
% components N_n = (u.grad u)_x,y,z and u.grad rho of the pair are built from the rotating
% polarizations, and the vertical velocity of each radiated wavevector on the cone
% D(K) = omega_s is the residue of the causal pole (Appendix C),
%   W(K) = i S(K)/(2 omega_s |Cg_z(K)|),   S = sigma_w^n N_n   (Eq. SigmaCompact),
% with the flux 1/2 Re(p w*), p = Pi_p w.  For f = 0 it equals ttSecondaryFluxGeneral.
% Returns T.up, T.dn (radiated energy fluxes), T.dFup, T.dFdn (azimuthal densities on
% T.psi), T.psiUp, T.psiDn (flux-weighted horizontal directions, deg), T.phUp, T.phDn
% (phase of w at the collision point relative to the forcing carrier, deg), T.KhUp, T.KzUp,
% T.KhDn, T.KzDn (flux-weighted horizontal and vertical wavenumbers) and T.om.
% S.up, S.dn (second output): radiated spectrum, w(x) = Re{exp(-i omega t) sum_j W_j wgt_j
% exp(i K_j.(x - xc))}, restricted to the part carrying 99.99% of |W|^2 wgt (for ttField).
% Empty if omega_s is outside (f, N).
if nargin < 9 || isempty(npsi), npsi = 721; end
if nargin < 10 || isempty(nkap), nkap = 2000; end
if nargin < 11 || isempty(kfac), kfac = 14; end
k1 = k1(:);  k2 = k2(:);  T = [];  S = struct();
w1 = sqrt((k1(1)^2 + k1(2)^2 + f^2*k1(3)^2)/sum(k1.^2));
w2 = sqrt((k2(1)^2 + k2(2)^2 + f^2*k2(3)^2)/sum(k2.^2));
om = w1 + pm*w2;  if ~(om > f && om < 1), return; end
if pm > 0, cj = @(a) a; else, cj = @conj; end
kc = k1 + pm*k2;  B2c = cj(B2);  A2c = cj(A2);  B = B1 + B2c;  Bi = inv(B);
c0 = A1*A2c*(2*pi)^1.5/sqrt(det(B));
[pu1, pv1, ~, pr1] = ttPolarization(k1, w1, f);  [pu2, pv2, ~, pr2] = ttPolarization(k2, w2, f);
u1 = [pu1 pv1 1];  u2 = cj([pu2 pv2 1]);  q1 = [pu1 pv1 1 pr1];  q2 = cj([pu2 pv2 1 pr2]);
kk2 = pm*k2;  ct = sqrt((1 - om^2)/(om^2 - f^2));
smin = 1/sqrt(max(real(eig(B))));
km = hypot(kc(1), kc(2)) + abs(kc(3))/ct + kfac/smin;
kap = linspace(km/4000, km, nkap).';  dk = kap(2) - kap(1);
psi = linspace(-pi, pi, npsi + 1);  psi = psi(1:end - 1);  dps = psi(2) - psi(1);
[KAP, PSI] = ndgrid(kap, psi);
nm = {'Up', 'Dn'};  sg = [1 -1];  T.psi = psi;  T.om = om;
for j = 1:2
    K = [KAP(:).'.*cos(PSI(:).'); KAP(:).'.*sin(PSI(:).'); -sg(j)*ct*KAP(:).'];
    q = K - repmat(kc, 1, size(K, 2));
    Gh = c0*exp(-0.5*sum(q.*(Bi*q), 1));
    s12 = 1i*Gh.*(u1*kk2 + u1*(B2c*(Bi*q)));          % u1 . grad (field 2)
    s21 = 1i*Gh.*(u2*k1 + u2*(B1*(Bi*q)));            % u2 . grad (field 1)
    Nh = cell(1, 4);  for n = 1:4, Nh{n} = 0.5*(q2(n)*s12 + q1(n)*s21); end
    Kx = K(1, :);  Ky = K(2, :);  Kz = K(3, :);  kap2 = Kx.^2 + Ky.^2;  K2 = kap2 + Kz.^2;
    Sw = (-Kz.*(f*Ky + 1i*Kx*om)./K2).*Nh{1} + (Kz.*(f*Kx - 1i*Ky*om)./K2).*Nh{2} ...
        + (1i*om*kap2./K2).*Nh{3} + (kap2./K2).*Nh{4};
    cgz = abs(Kz.*kap2*(1 - f^2)./(om*K2.^2));
    W = 1i*Sw./(2*om*cgz);  p = (om^2 - 1)./(om*Kz).*W;
    wgt = sqrt(kap2)*dk*dps;
    dF = sg(j)*0.5*real(conj(W).*p).*wgt/(4*pi^2);
    T.(lower(nm{j})) = sum(dF);
    T.(['dF' lower(nm{j})]) = sum(reshape(dF, nkap, npsi), 1)/dps;
    T.(['psi' nm{j}]) = angle(sum(dF.*exp(1i*PSI(:).')))*180/pi;
    T.(['ph' nm{j}]) = angle(sum(W.*wgt))*180/pi;
    T.(['Kh' nm{j}]) = sum(abs(dF).*sqrt(kap2))/sum(abs(dF));      % flux-weighted |K_h| and |K_z|
    T.(['Kz' nm{j}]) = sum(abs(dF).*abs(Kz))/sum(abs(dF));
    if nargout > 1
        e = abs(W).^2.*wgt;  [es, o] = sort(e, 'descend');  c = cumsum(es)/sum(es);
        sel = o(1:find(c >= 0.9999, 1));
        S.(lower(nm{j})) = struct('K', K(:, sel), 'W', W(sel), 'wgt', wgt(sel));
    end
end
end
