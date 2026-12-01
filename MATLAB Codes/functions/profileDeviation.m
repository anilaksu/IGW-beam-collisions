function [dev, lin] = profileDeviation(shape, x, n)
%PROFILEDEVIATION  L2 deviation of a laterally dispersed tube beam from its generated profile
% dev(x) = ||A(s) - A(0)|| / ||A(0)||, x = s/L_d = (D/P)(s/sigma), for the profile shape
% ('gauss', 'sech', 'supergauss') of Eqs. (TubeEnvelope) and (Profiles):
%   dev^2 = int 4 sin^2(x sigma^2 p_zeta^2/4) |A0^(p)|^2 dp / int |A0^(p)|^2 dp,
% and its small-x form lin = (x/2) sigma^2 ||d2A0/dzeta2|| / ||A0|| = sqrt(3/32) c2 x.
if nargin < 3, n = 1024; end
L = 40;  s = -L + 2*L*(0:n - 1)/n;  ds = s(2) - s(1);  [E, Z] = ndgrid(s, s);
Pw = abs(fft2(transverseProfile(shape, hypot(E, Z), 1))).^2;
q = 2*pi/(n*ds)*[0:n/2 - 1, -n/2:-1];  [~, QZ] = ndgrid(q, q);
dev = zeros(size(x));
for i = 1:numel(x), dev(i) = sqrt(sum(sum(4*sin(x(i)*QZ.^2/4).^2.*Pw))/sum(Pw(:))); end
lin = 0.5*x*sqrt(sum(sum(QZ.^4.*Pw))/sum(Pw(:)));
end
