function S = transferCoefficients(K, om, f)
%TRANSFERCOEFFICIENTS  transfer coefficients sigma_q^n of Appendix C (N = rho0 = g = 1)
% S(q, n) for the response q = u, v, w, p, rho (rows 1-5) to the forcing
% components n = u, v, w, rho (columns 1-4) at the wavevector K and the
% frequency om, Eq. (SigmaCompact): q^ = -S N^/(om^2 - D^2(K)).
kx = K(1);  ky = K(2);  kz = K(3);  kap2 = kx^2 + ky^2;  k2 = kap2 + kz^2;  kh = [kx ky];
a = [1i*om*kx + f*ky, 1i*om*ky - f*kx];          % a_l = i om k_l + f e_lm k_m
b = [om*kx + 1i*f*ky, om*ky - 1i*f*kx];          % b_l = om k_l + i f e_lm k_m
e = [0 1; -1 0];  S = zeros(5, 4);
for l = 1:2
    for m = 1:2
        S(l, m) = 1i/(om*k2)*((1 - om^2)*(kh(l)*kh(m) - kap2*(l == m)) + om*kz^2*(om*(l == m) + 1i*f*e(l, m)));
    end
    S(l, 3) = -1i*kz*b(l)/k2;  S(l, 4) = -kz*b(l)/(om*k2);
end
S(3, 1:2) = -kz*a/k2;  S(3, 3) = 1i*om*kap2/k2;  S(3, 4) = kap2/k2;
S(4, 1:2) = (1 - om^2)*a/(om*k2);  S(4, 3) = 1i*kz*(f^2 - om^2)/k2;  S(4, 4) = kz*(f^2 - om^2)/(om*k2);
S(5, 1:2) = -1i*kz*a/(om*k2);  S(5, 3) = -kap2/k2;  S(5, 4) = 1i*(om^2*k2 - f^2*kz^2)/(om*k2);
end
