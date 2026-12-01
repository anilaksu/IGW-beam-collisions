function d = carrierShift(runDir)
%CARRIERSHIFT  carrier-wavenumber shift of a generated beam across the ray
% The phase difference between the simulated W and the theory with lateral dispersion
% is fitted on the effective cross-sections at s = 0, 2, 4 by a0 + a1 eta + a2 y' +
% a3 eta^2 + a4 y'^2; |a1| is the shift of the carrier wavenumber along k.  It is compared
% with 1/(sigma^2 |k|): a forcing region of fixed frequency generates each wavenumber
% component in proportion to 1/|Cg|, proportional to |k|, which moves the centroid of a
% Gaussian spectrum of width 1/sigma by 1/(sigma^2 |k|).
M = readRunMeta(runDir);  S = singleBeamTheory(M);  W = readHarmonic(M.dir, M, 'w', 0);
a1 = zeros(1, 3);  s0 = [0 2 4];
for i = 1:3
    [P, ~, eta, yl] = discQuad(S.xc, S.c, s0(i), 2*S.sig);
    o = rbfInterp(M, {W}, P);  Wt = S.theory(P);
    m = abs(Wt) > 0.3*max(abs(Wt));
    dphi = unwrap(angle(o{1}(m).*conj(Wt(m))));
    A = [ones(nnz(m), 1), eta(m), yl(m), eta(m).^2, yl(m).^2];  x = A\dphi;  a1(i) = x(2);
end
d.run = M.name;  d.dk_measured = mean(abs(a1));  d.dk_range = [min(abs(a1)), max(abs(a1))];
d.dk_predicted = 1/(S.sig^2*norm(S.k));  d.sigma_k = S.sig*norm(S.k);
end
