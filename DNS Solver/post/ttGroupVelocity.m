function [cg, om] = ttGroupVelocity(k, f)
%TTGROUPVELOCITY  group velocity and frequency of the wavevector k (N = 1)
if nargin < 2, f = 0; end
k2 = sum(k.^2);  om = sqrt((k(1)^2 + k(2)^2 + f^2*k(3)^2)/k2);
cg = [k(1)*(1 - om^2), k(2)*(1 - om^2), -k(3)*(om^2 - f^2)]/(om*k2);
end
