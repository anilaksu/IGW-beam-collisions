function [B, a] = ttWidthMatrix(k, sigma, d, f)
%TTWIDTHMATRIX  inverse-width matrix of a beam envelope exp(-x'Bx/2) across its ray
% Isotropic tube (d = []): B = (I - xi xi')/sigma^2; beam dispersed laterally over the
% distance d from its generator (Eq. LateralDispersion): B = n n'/sigma^2 + zeta zeta'/q,
% q = sigma^2 + i omega_zz d/|Cg|, with the amplitude factor a = (sigma^2/q)^(1/2).
% Optional f: background rotation (default 0).
if nargin < 4, f = 0; end
[cg, ~] = ttGroupVelocity(k, f);  xi = cg(:)/norm(cg);
if nargin < 3 || isempty(d), B = (eye(3) - xi*xi.')/sigma^2;  a = 1;  return; end
zt = cross([0; 0; 1], xi);  zt = zt/norm(zt);  n = cross(zt, xi);  n = n/norm(n);
om = @(kk) sqrt((kk(1)^2 + kk(2)^2 + f^2*kk(3)^2)/sum(kk.^2));  h = 1e-3*norm(k);  kv = k(:);
wzz = (om(kv + h*zt) - 2*om(kv) + om(kv - h*zt))/h^2;
q = sigma^2 + 1i*wzz*d/norm(cg);
B = n*n.'/sigma^2 + zt*zt.'/q;  a = sqrt(sigma^2/q);
end
