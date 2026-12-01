function [psi, up] = wedgeRays(k1, k2, pm, f, n)
%WEDGERAYS  horizontal directions (deg) of the secondary rays of the wedge criterion
% Positive combinations of k1 and pm*k2 on the cone D(K) = omega1 + pm*omega2; up(i)
% is true for an upward ray.  f: Coriolis parameter (N = 1); n: number of samples.
if nargin < 4, f = 0; end
if nargin < 5, n = 200001; end
[~, w1] = ttGroupVelocity(k1, f);  [~, w2] = ttGroupVelocity(k2, f);
om = w1 + pm*w2;  th = asin(sqrt((om^2 - f^2)/(1 - f^2)));
a = linspace(0, pi/2, n);  a = a(2:end-1).';
K = cos(a)*k1(:).'/norm(k1) + sin(a)*pm*k2(:).'/norm(k2);
ang = atan2(hypot(K(:, 1), K(:, 2)), abs(K(:, 3))) - th;
idx = find(sign(ang(1:end-1)) ~= sign(ang(2:end)));
psi = zeros(numel(idx), 1);  up = false(numel(idx), 1);
for i = 1:numel(idx)
    cg = ttGroupVelocity(K(idx(i), :), f);
    psi(i) = atan2(cg(2), cg(1))*180/pi;  up(i) = cg(3) > 0;
end
end
