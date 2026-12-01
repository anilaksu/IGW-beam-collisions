function R = motherProfiles(th, kapSig, d, n)
%MOTHERPROFILES  envelope and carrier of a mother wave for the three transverse profiles
% Tube beam with the wavevector k = kappa (cos 0, sin 0, -cot th) (kappa = 2 pi, lengths in
% lambda_x, N = 1, f = 0), generated with the Gaussian, sech and super-Gaussian profiles
% of Eqs. (TubeEnvelope) and (Profiles) (same second moment of |A|^2) with the widths
% sigma = kapSig/kappa, and dispersed laterally over the distance d to the collision point
% (Eq. Fresnel, omega_eta_eta = 0).  For each profile m and width j, R.E{m, j} is the
% envelope A(eta, zeta)/A0 at the collision point (profileEnvelope) and R.T(m, j, :) the
% measures of Table (MotherProfiles):
%   1 d/L_d, 2 |A(0,0)|/A0, 3 arg A(0,0) (deg), 4 horizontal rms width / generated one,
%   5 arg A(0, sigma) - arg A(0, 0) (deg), 6 carrier wavelengths 2 sigma |k|/(2 pi) across the beam,
%   7 fraction of the energy of the transverse spectrum of the generated beam with |p| > |k|/2
%     (Hankel transform of g(r)),
%   8 fraction of the energy within the rms radius sigma at the collision,
%   9 ||grad_perp A||_2/(|k| ||A||_2) at the collision, 10 the same for the generated beam (L2 norm of the
%     transverse variation of the envelope relative to that of the carrier exp(i k.x); invariant along the ray),
%   11 ||lap_perp A||_2/(|k|^2 ||A||_2) at the collision.
if nargin < 4, n = 512; end
shp = {'gauss', 'sech', 'supergauss'};
kap = 2*pi;  k = [kap, 0, -kap/tan(th)];  K = norm(k);
[cx, cy, cz] = groupVelocity(1, 0, k(1), k(2), k(3));  cg = norm([cx cy cz]);
R.k = k;  R.K = K;  R.cg = cg;  R.kapSig = kapSig;  R.d = d;  R.shape = shp;
R.E = cell(3, numel(kapSig));  R.E0 = R.E;  R.T = zeros(3, numel(kapSig), 11);
for j = 1:numel(kapSig)
    sig = kapSig(j)/kap;
    for m = 1:3
        E = profileEnvelope(k, sig, shp{m}, d, n);  E0 = profileEnvelope(k, sig, shp{m}, [], n);
        s = E.s;  ds = s(2) - s(1);  [Eg, Zg] = ndgrid(s, s);  i0 = find(abs(s) == min(abs(s)), 1);
        wzz = E.a*cg/d;  Ld = sig^2*cg/wzz;
        A = E.g;  A0 = E0.g;  w2 = abs(A).^2;  w0 = abs(A0).^2;
        mz = sum(w2(:).*Zg(:).^2)/sum(w2(:));  [~, Z0] = ndgrid(E0.s, E0.s);  mz0 = sum(w0(:).*Z0(:).^2)/sum(w0(:));
        [~, is] = min(abs(s - sig));
        r = linspace(0, 12*sig, 3001);  p = linspace(0, 60/sig, 4001);    % Hankel transform of g(r)
        Ah = besselj(0, p(:)*r)*(transverseProfile(shp{m}, r, sig).*r).';  Ph = abs(Ah).^2.*p(:);
        R.T(m, j, 1:8) = [d/Ld, abs(A(i0, i0)), angle(A(i0, i0))*180/pi, sqrt(mz/mz0), ...
                        angle(A(i0, is)/A(i0, i0))*180/pi, 2*sig*K/(2*pi), ...
                        trapz(p(p >= K/2), Ph(p >= K/2))/trapz(p, Ph), sum(w2(hypot(Eg(:), Zg(:)) <= sig))/sum(w2(:))];
        nA = sum(w2(:));  L2 = sqrt(sum(abs(E.ge(:)).^2 + abs(E.gz(:)).^2)/nA)/K;  L20 = sqrt(sum(abs(E0.ge(:)).^2 + abs(E0.gz(:)).^2)/sum(w0(:)))/K;
        nq = numel(s);  kq = 2*pi/(nq*ds)*[0:nq/2 - 1, -nq/2:-1];  [Kq1, Kq2] = ndgrid(kq, kq);
        lapA = ifft2(-(Kq1.^2 + Kq2.^2).*fft2(A));  L2b = sqrt(sum(abs(lapA(:)).^2)/nA)/K^2;
        R.T(m, j, 9:11) = [L2, L20, L2b];
        R.E{m, j} = struct('s', s, 'A', A, 'i0', i0, 'sigma', sig, 'Ld', Ld);
        R.E0{m, j} = struct('s', E0.s, 'A', A0);
    end
end
end
