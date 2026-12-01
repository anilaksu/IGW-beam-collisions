function P = beamPowerK(k, sigma)
%BEAMPOWERK  energy flux of a Gaussian tube beam of unit vertical-velocity amplitude
% with wavevector k and width sigma (f = 0, N = rho0 = g = 1)
om = sqrt((k(1)^2 + k(2)^2)/sum(k.^2));  [u, v, ~, r] = sheetPolarization(k, om, 0);
[cx, cy, cz] = groupVelocity(1, 0, k(1), k(2), k(3));
P = (0.25*(abs(u)^2 + abs(v)^2 + 1) + 0.25*abs(r)^2)*norm([cx cy cz])*pi*sigma^2;
end
