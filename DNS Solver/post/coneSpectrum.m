function [K, W, wgt, kap, psi, side, sz] = coneSpectrum(k1, k2, A1, A2, B1, B2, pm, npsi, nkap, kmaxScale, closedPsi)
%CONESPECTRUM  radiated vertical-velocity spectrum on the dispersion cone (upward, downward)
% Forcing of the non-rotating vertical-velocity equation by two beams with Gaussian
% envelopes exp(-x'B_i x/2) (closed-form spectrum) and the residues of Appendix D.  K{j},
% W{j} for j = 1 (upward) and 2 (downward), on the grid kap x psi (psi in [-pi, pi],
% endpoint included if closedPsi), and the weights kap dkap dpsi.
k1 = k1(:);  k2 = k2(:);
[~, w1] = ttGroupVelocity(k1, 0);  [~, w2] = ttGroupVelocity(k2, 0);
om = w1 + pm*w2;
if pm > 0, cj = @(z) z; else, cj = @(z) conj(z); end
kc = k1 + pm*k2;  B2c = cj(B2);  A2c = cj(A2);  B = B1 + B2c;  Bi = inv(B);
c0 = A1*A2c*(2*pi)^1.5/sqrt(det(B));
[pu1, pv1, ~, pr1] = ttPolarization(k1, w1, 0);  [pu2, pv2, ~, pr2] = ttPolarization(k2, w2, 0);
u1 = [pu1 pv1 1];  u2 = cj([pu2 pv2 1]);  q1 = [pu1 pv1 1 pr1];  q2 = cj([pu2 pv2 1 pr2]);
kk2 = pm*k2;  thS = asin(om);  cotS = 1/tan(thS);
smin = 1/sqrt(max(real(eig(B))));
if isempty(kmaxScale), km = norm(kc) + 14/smin; else, km = norm(kc) + 14/kmaxScale; end
kap = linspace(km/4000, km, nkap);
if closedPsi, psi = linspace(-pi, pi, npsi); else, psi = -pi + 2*pi*(0:npsi - 1)/npsi; end
[KAP, PSI] = ndgrid(kap, psi);  sz = size(KAP);
side.om = om;  side.s = [1 -1];
K = cell(1, 2);  W = cell(1, 2);
for j = 1:2
    s = side.s(j);
    Kj = [KAP(:).'.*cos(PSI(:).'); KAP(:).'.*sin(PSI(:).'); -s*KAP(:).'*cotS];
    q = bsxfun(@minus, Kj, kc);
    Gh = c0*exp(-0.5*sum(q.*(Bi*q), 1));
    s12 = 1i*Gh.*(u1*kk2 + u1*(B2c*(Bi*q)));
    s21 = 1i*Gh.*(u2*k1 + u2*(B1*(Bi*q)));
    Nh = @(m) 0.5*(q2(m)*s12 + q1(m)*s21);
    kh = hypot(Kj(1, :), Kj(2, :));
    R = -1i*om*kh.^2.*Nh(3) + 1i*om*Kj(3, :).*(Kj(1, :).*Nh(1) + Kj(2, :).*Nh(2)) - kh.^2.*Nh(4);
    K{j} = Kj;  W{j} = -1i./(kh*sin(2*thS)).*R;
end
wgt = KAP(:).'*(kap(2) - kap(1))*(psi(2) - psi(1));
end
