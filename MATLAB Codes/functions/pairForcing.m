function R = pairForcing(k1v, k2v, w1, w2, pm, f, variant)
%PAIRFORCING  vertical-velocity-equation forcing of a pair of plane waves
% forcing of a pair of plane waves (unit vertical velocities):
%  'wequation': forcing of the non-rotating vertical-velocity equation of
%               Appendix D (f is ignored: polarizations and forcing at f = 0)
%  'cramer'   : |K|^2 sigma_w^n N_n from the Cramer's-rule solution with
%               background rotation f
if strcmp(variant, 'wequation'), f = 0; end
[u1, v1, ~, r1] = sheetPolarization(k1v, w1, f);  [u2, v2, ~, r2] = sheetPolarization(k2v, w2, f);
U1 = [u1 v1 1];  U2 = [u2 v2 1];
if pm < 0, U2 = conj(U2); r2 = conj(r2); k2v = -k2v; end
s12 = 1i*sum(U1.*k2v);  s21 = 1i*sum(U2.*k1v);
Nu = s12*U2(1) + s21*U1(1);  Nv = s12*U2(2) + s21*U1(2);  Nw = s12 + s21;  Nr = s12*r2 + s21*r1;
K = k1v + k2v;  om = w1 + pm*w2;  kap2 = K(1)^2 + K(2)^2;  kz = K(3);  K2 = sum(K.^2);
if strcmp(variant, 'wequation')
    R = -(-1i*om)*(-kap2)*Nw + (-1i*om)*(1i*kz)*(1i*K(1)*Nu + 1i*K(2)*Nv) - kap2*Nr;
else
    sw = [-kz*(f*K(2) + 1i*K(1)*om), kz*(f*K(1) - 1i*K(2)*om), 1i*om*kap2, kap2]/K2;
    R = -K2*(sw*[Nu; Nv; Nw; Nr]);
end
end
