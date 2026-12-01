function [wv, Pm, Dm] = propagationDispersion(N, f, kH, ksig)
%PROPAGATIONDISPERSION  propagation (P) and dispersion (D) measures of the envelope equation
% P = |Cg|/sigma, D = max|eig(d2 omega/dk dk)|/sigma^2 for kappa*sigma = ksig
sig = ksig/kH;
omf = @(k) sqrt((N^2*(k(1)^2 + k(2)^2) + f^2*k(3)^2)/sum(k.^2));
wv = linspace(f*(1 + 1e-3) + 1e-3, N*(1 - 1e-3), 300);  Pm = zeros(size(wv));  Dm = Pm;
for i = 1:numel(wv)
    k = [0, kH, getkz(wv(i), N, f, 0, kH)];
    [a, b, c] = groupVelocity(N, f, k(1), k(2), k(3));  Pm(i) = norm([a b c])/sig;
    hh = 1e-4*norm(k);  H = zeros(3);
    for m = 1:3
        for n = 1:3
            em = zeros(1, 3); em(m) = hh;  en = zeros(1, 3); en(n) = hh;
            H(m, n) = (omf(k+em+en) - omf(k+em-en) - omf(k-em+en) + omf(k-em-en))/(4*hh^2);
        end
    end
    Dm(i) = max(abs(eig(H)))/sig^2;
end
end
