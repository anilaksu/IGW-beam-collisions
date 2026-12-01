function [xb, yb, zb] = collisionBox(k1, k2, sigma, xc, nsig, res)
%COLLISIONBOX  grid of the collision region
L = nsig*sigma;  km = abs(k1) + abs(k2) + 6/sigma;  d = res*pi./km;
xb = xc(1) + (-L:d(1):L);  yb = xc(2) + (-L:d(2):L);  zb = xc(3) + (-L:d(3):L);
end
