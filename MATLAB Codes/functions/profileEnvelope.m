function E = profileEnvelope(k, sigma, shape, d, n)
%PROFILEENVELOPE  envelope of a tube beam with the profile shape at the collision
% The transverse profile g(r) of Eq. (Profiles) (transverseProfile: 'gauss', 'sech',
% 'supergauss', same second moment) is dispersed over the distance d from the
% generator with the paraxial equation of Eq. (LateralDispersion): its spectrum
% across the ray in the horizontal direction zeta is multiplied by
% exp(-i a k_zeta^2/2), a = omega_zz d/|Cg| (omega_eta_eta = 0, Eq. Fresnel);
% d = [] for ideal tube beams.  f = 0, N = 1.  Returns the beam frame (xi, eta,
% zeta), the grid s and the arrays g, dg/deta, dg/dzeta on it (g(eta, zeta)),
% the area int |g|^2 dA and the second moment m2 = int r^2|g|^2 dA/area.
if nargin < 5, n = 1024; end
[cx, cy, cz] = groupVelocity(1, 0, k(1), k(2), k(3));  cg = [cx cy cz];
E.xi = cg/norm(cg);  zt = cross([0 0 1], E.xi);  E.zeta = zt/norm(zt);  E.eta = cross(E.xi, E.zeta);
a = 0;
if ~isempty(d)
    om = @(kk) sqrt((kk(1)^2 + kk(2)^2)/sum(kk.^2));  hk = 1e-3*norm(k);
    wzz = (om(k + hk*E.zeta) - 2*om(k) + om(k - hk*E.zeta))/hk^2;  a = wzz*d/norm(cg);
end
wz = sigma*sqrt(1 + (a/sigma^2)^2);  L = 10*max(sigma, wz) + 6*sigma;
s = -L + 2*L*(0:n - 1)/n;  ds = s(2) - s(1);
[Eg, Zg] = ndgrid(s, s);                                    % g(eta, zeta)
g = complex(transverseProfile(shape, hypot(Eg, Zg), sigma));
kq = 2*pi/(n*ds)*[0:n/2 - 1, -n/2:-1];
g = ifft(bsxfun(@times, fft(g, [], 2), exp(-0.5i*a*kq.^2)), [], 2);
E.g = g;  E.ge = ifft(bsxfun(@times, 1i*kq.', fft(g, [], 1)), [], 1);
E.gz = ifft(bsxfun(@times, 1i*kq, fft(g, [], 2)), [], 2);
E.s = s;  E.L = L;  E.width = max(sigma, wz);  E.a = a;
w2 = abs(g).^2;  E.area = sum(w2(:))*ds^2;  E.m2 = sum(w2(:).*(Eg(:).^2 + Zg(:).^2))*ds^2/E.area;
end
