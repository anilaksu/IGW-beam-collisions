function [alpha, th, K] = viscousDecay(M, k1, k2, pm, side)
%VISCOUSDECAY  viscous decay rate of the energy flux per unit length along the ray
% (nu + kappa)|K|^2/|Cg| at the radiated wavevector K of the cone nearest to the carrier
% k1 + pm*k2 (side 'up' or 'dn'); th is the inclination of the secondary beam (rad).
kc = k1(:).' + pm*k2(:).';  [~, w1] = ttGroupVelocity(k1);  [~, w2] = ttGroupVelocity(k2);  om = w1 + pm*w2;
th = asin(om);  c = 1/tan(th);  kh = hypot(kc(1), kc(2));  sg = 1 - 2*strcmp(side, 'up');
ks = max((kh + sg*kc(3)*c)/(1 + c^2), 1e-6);
K = [ks*kc(1)/kh, ks*kc(2)/kh, sg*ks*c];  cg = ttGroupVelocity(K);
alpha = (M.input.nu + M.input.kappa)*sum(K.^2)/norm(cg);
end
