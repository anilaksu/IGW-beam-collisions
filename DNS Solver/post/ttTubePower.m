function P = ttTubePower(k, A0, sigma, f)
%TTTUBEPOWER  energy flux of a Gaussian tube beam, w amplitude A0, envelope exp(-r^2/2 sigma^2)
% optional f: background rotation (default 0)
if nargin < 4, f = 0; end
[cg, om] = ttGroupVelocity(k, f);  [u, v, ~, r] = ttPolarization(k, om, f);
E = 0.25*(abs(u)^2 + abs(v)^2 + 1) + 0.25*abs(r)^2;
P = E*norm(cg)*pi*sigma^2*abs(A0)^2;
end
