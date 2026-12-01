function [dn, up] = fluxProfile(M, ifreq, zs)
%FLUXPROFILE  downward and upward energy flux of a harmonic through the planes z = -zs, +zs
% (relative to z = 0, the height of the collision point of all simulations)
dn = zeros(size(zs));  up = dn;
for i = 1:numel(zs)
    q = planeFlux(M, ifreq, -zs(i));  dn(i) = -sum(q(:))*M.dA;
    q = planeFlux(M, ifreq, zs(i));   up(i) = sum(q(:))*M.dA;
end
end
