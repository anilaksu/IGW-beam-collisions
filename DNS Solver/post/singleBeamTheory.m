function S = singleBeamTheory(M)
%SINGLEBEAMTHEORY  steady theory of the generated mother wave of a single-beam simulation
% W_th = A0 E(s, eta, zeta) exp(-(nu + kappa)|k|^2 s/(2|Cg|)) exp(i k.(x - xc)), s along the
% ray from xc (where the wave maker compensates the viscous loss), eta across the ray in
% its vertical plane, zeta horizontal across it:
%   tube beam (Eq. TubeEnvelope, no dispersion):  E = g(r_perp)
%   lateral dispersion (Eq. LateralDispersion):   Gaussian: E = (sigma^2/q)^(1/2)
%       exp(-eta^2/2 sigma^2 - zeta^2/2q), q = sigma^2 + i omega_zz (s + d)/|Cg|; other
%       profiles: g dispersed in zeta with the paraxial propagator (profileEnvelope);
%       for a focused wave maker, s + d is replaced by s (waist at xc).
% S.theory(P, model) returns W_th at the points P (M x 3), model 'dispersive' or 'tube',
% and s; S also holds k, omega, xc, c (ray direction), sigma, A0, d, wzz, Cg, decay.
b = M.beam(1);  S.k = b.k;  S.om = b.omega;  S.xc = b.xc;  S.sig = M.input.beam1_sigma;
S.A0 = M.input.beam1_amp;  S.d = M.input.beam1_distance;  S.profile = b.profile;
% focused wave maker (beam1_focus = 1): the beam has its waist at xc, and the lateral dispersion
% is measured from there, q = sigma^2 + i omega_zz s/|Cg| (s < 0 upstream)
S.focus = isfield(M.input, 'beam1_focus') && M.input.beam1_focus == 1;
cg = b.cg;  S.c = cg/norm(cg);  S.Cg = norm(cg);
S.decay = (M.input.nu + M.input.kappa)*sum(S.k.^2)/(2*S.Cg);
[S.ey, ~] = rayFrame(S.c);
om = @(kk) sqrt((M.N^2*(kk(1)^2 + kk(2)^2) + M.f^2*kk(3)^2)/sum(kk.^2));  h = 1e-3*norm(S.k);
S.wzz = (om(S.k + h*S.ey) - 2*om(S.k) + om(S.k - h*S.ey))/h^2;
cache = containers.Map('KeyType', 'double', 'ValueType', 'any');
S.theory = @theory;

    function [W, s, rp] = theory(P, model)
        if nargin < 2, model = 'dispersive'; end
        D = bsxfun(@minus, P, S.xc(:).');  s = D*S.c(:);  yl = D*S.ey(:);
        rp2 = sum(D.^2, 2) - s.^2;  eta2 = max(rp2 - yl.^2, 0);  rp = sqrt(max(rp2, 0));
        car = exp(1i*(D*S.k(:)) - S.decay*s);
        sig = S.sig;
        if ~strcmp(S.profile, 'gauss')
            a = S.wzz*dispDist(s)/S.Cg;  if strcmp(model, 'tube'), a = 0*a; end
            env = dispersedProfile(sqrt(eta2), yl, a);
        elseif strcmp(model, 'tube')
            env = exp(-rp2/(2*sig^2));
        else
            q = sig^2 + 1i*S.wzz*dispDist(s)/S.Cg;
            env = sqrt(sig^2./q).*exp(-yl.^2./(2*q) - eta2/(2*sig^2));
        end
        W = S.A0*env.*car;
    end

    function ds = dispDist(s)
        if S.focus, ds = s; else, ds = max(s + S.d, 0); end
    end

    function out = dispersedProfile(eta, zeta, a)
        sig = S.sig;  key = round(a/(0.01*sig^2));  out = zeros(size(eta));
        for kk = unique(key).'
            if ~isKey(cache, kk)
                aa = kk*0.01*sig^2;  L = 12*sig + 4*abs(aa)/sig;  n = 512;
                g1 = -L + 2*L*(0:n - 1)/n;  [Eg, Zg] = ndgrid(g1, g1);
                g = complex(transverseProfile(S.profile, hypot(Eg, Zg), sig));
                kq = 2*pi/(2*L)*[0:n/2 - 1, -n/2:-1];
                cache(kk) = {g1, ifft(bsxfun(@times, fft(g, [], 2), exp(-0.5i*aa*kq.^2)), [], 2)};
            end
            G = cache(kk);  m = key == kk;
            out(m) = interp2(G{1}, G{1}, real(G{2}), zeta(m), eta(m), 'linear', 0) + ...
                     1i*interp2(G{1}, G{1}, imag(G{2}), zeta(m), eta(m), 'linear', 0);
        end
    end
end
