function R = beamSections(M, S, sgrid)
%BEAMSECTIONS  error and energy flux of a simulated mother wave on its cross-sections
% On the effective cross-sections D(s) = {r_perp <= 2 sigma} (98% of the energy flux of a
% Gaussian beam) at the distances sgrid along the ray: relative L2 error of W with respect
% to the theory with lateral dispersion (e) and to the tube beam (e0), errors of |W| (ea,
% ea0), and the energy flux through D of the simulation (F, from u, v, w, p interpolated by
% local RBF) and of the theories (Fth, Fth0).
if exist(fullfile(M.dir, 'harm_u_0.c128'), 'file')
    fl = {readHarmonic(M.dir, M, 'u', 0), readHarmonic(M.dir, M, 'v', 0), readHarmonic(M.dir, M, 'w', 0), readHarmonic(M.dir, M, 'p', 0)};
else                                       % only w and p stored: u, v from p (free wave, outside the forcing region)
    Ph = readHarmonic(M.dir, M, 'p', 0);  [Uh, Vh] = uvFromP(M, Ph, S.om);
    fl = {Uh, Vh, readHarmonic(M.dir, M, 'w', 0), Ph};  clear Uh Vh Ph
end
[pu, pv, pp] = ttPolarization(S.k, S.om, M.f);  c = S.c;
n = numel(sgrid);  R = struct('e', zeros(1, n), 'ea', zeros(1, n), 'e0', zeros(1, n), 'ea0', zeros(1, n), ...
                              'F', zeros(1, n), 'Fth', zeros(1, n), 'Fth0', zeros(1, n));
mods = {'dispersive', 'e', 'ea', 'Fth'; 'tube', 'e0', 'ea0', 'Fth0'};
for i = 1:n
    [P, wq] = discQuad(S.xc, c, sgrid(i), 2*S.sig);
    o = rbfInterp(M, fl, P);
    Ud = o{1}*c(1) + o{2}*c(2) + o{3}*c(3);
    R.F(i) = sum(wq.*0.5.*real(o{4}.*conj(Ud)));
    for m = 1:2
        Wt = S.theory(P, mods{m, 1});  nt = sqrt(sum(wq.*abs(Wt).^2));
        R.(mods{m, 2})(i) = sqrt(sum(wq.*abs(o{3} - Wt).^2))/nt;
        R.(mods{m, 3})(i) = sqrt(sum(wq.*(abs(o{3}) - abs(Wt)).^2))/nt;
        Un = (pu*c(1) + pv*c(2) + c(3))*Wt;
        R.(mods{m, 4})(i) = sum(wq.*0.5.*real(pp*Wt.*conj(Un)));
    end
end
end
