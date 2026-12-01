function [u, v, p, r] = ttPolarization(k, om, f)
%TTPOLARIZATION  u, v, p, rho per unit vertical velocity (N = rho0 = g = 1)
if nargin < 3, f = 0; end
p = (om^2 - 1)/(om*k(3));
u = p*(om*k(1) + 1i*f*k(2))/(om^2 - f^2);  v = p*(om*k(2) - 1i*f*k(1))/(om^2 - f^2);  r = 1i/om;
end
