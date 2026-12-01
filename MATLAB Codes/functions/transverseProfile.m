function [g, h, area] = transverseProfile(shape, r, sigma)
%TRANSVERSEPROFILE  transverse profile g(r) of a tube beam and h = -g'(r)/(r g(r))
% The sech and super-Gaussian profiles have the same second moment of g^2
% as the Gaussian of width sigma, int r^2 g^2 dA / int g^2 dA = sigma^2.
% area = int g^2 dA over the cross-section (pi sigma^2 for the Gaussian).
switch shape
    case 'gauss'
        g = exp(-r.^2/(2*sigma^2));  h = ones(size(r))/sigma^2;  area = pi*sigma^2;
    case 'sech'
        x = linspace(0, 60, 600001);  w = x.*sech(x).^2;
        a = sigma/sqrt(trapz(x, x.^2.*w)/trapz(x, w));
        g = sech(r/a);  t = r/a;  h = tanh(t)./max(t, 1e-12)/a^2;  h(t < 1e-6) = 1/a^2;
        area = 2*pi*a^2*trapz(x, w);
    case 'supergauss'
        b = sigma*pi^(1/4);                              % int x^3 e^{-x^4} / int x e^{-x^4} = 1/sqrt(pi)
        g = exp(-(r/b).^4/2);  h = 2*r.^2/b^4;  area = pi^(3/2)*b^2/2;
    otherwise
        error('transverseProfile: unknown shape %s', shape);
end
end
