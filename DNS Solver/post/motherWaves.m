function R = motherWaves(runDir)
%MOTHERWAVES  generated mother wave of a single-beam simulation vs. the theory
% Errors and energy flux on the effective cross-sections along the ray (beamSections), the
% field on the vertical plane of the ray and on the cross-section at s_x = floor(0.7 s_end)
% (RBF), and the numbers of the manuscript (R.num): lateral-dispersion length L_d, mean,
% maximum and final errors, error of the tube beam at x_c and at the end, flux ratio and
% flux at x_c relative to the nominal power.
M = readRunMeta(runDir);  S = singleBeamTheory(M);  c = S.c;  xc = S.xc;  sig = S.sig;  d = S.d;
[eh, n] = rayFrame(c);  Rr = 2*sig;
send = rayEnd(M, xc, c, Rr);  sg = (-d - 1.0):0.1:(send + 1e-9);
Sec = beamSections(M, S, sg);
area = transverseArea(S.profile, sig);
Pnom = ttTubePower(S.k, S.A0, sig)*area/(pi*sig^2);
W = readHarmonic(M.dir, M, 'w', 0);
ch = [c(1) c(2) 0]/norm(c(1:2));
xi = (-d*dot(c, ch) - 1.6*sig - 0.6):0.045:(send*dot(c, ch) + 2.2*sig);
zz = ((min(M.z) + 0.5*M.input.sponge_z):0.03:(max(M.z) - 0.5*M.input.sponge_z - 1e-9)) - xc(3);
[XI, ZZ] = ndgrid(xi, zz);
P = bsxfun(@plus, xc(:).', XI(:)*ch + ZZ(:)*[0 0 1]);
o = rbfInterp(M, {W}, P);  Wv = reshape(o{1}, size(XI));
[Wvt, sv] = S.theory(P);  Wvt(sv < -d) = NaN;  Wvt = reshape(Wvt, size(XI));
sx = floor(0.7*send);  gv = linspace(-2.2*sig, 2.2*sig, 61);  [YY, EE] = ndgrid(gv, gv);
Pc = bsxfun(@plus, xc(:).' + sx*c(:).', EE(:)*n + YY(:)*eh);
o = rbfInterp(M, {W}, Pc);  Wc = reshape(o{1}, size(YY));  Wct = reshape(S.theory(Pc), size(YY));
after = sg >= -d + 1.5*sig;  a0 = after & sg >= 0;
num.run = M.name;  num.omega = S.om;  num.up = c(3) > 0;  num.azimuth = atan2(c(2), c(1))*180/pi;
num.kappa_sigma = hypot(S.k(1), S.k(2))*sig;  num.sigma = sig;  num.d = d;  num.Cg = S.Cg;  num.wyy = S.wzz;
num.L_d = sig^2*S.Cg/abs(S.wzz);  num.s_end = send;  num.s_x = sx;
num.e_mean = mean(Sec.e(after));  num.e_max = max(Sec.e(after));  num.e_end = Sec.e(end);  num.ea_mean = mean(Sec.ea(after));
num.e0_at_0 = interp1(sg, Sec.e0, 0);  num.e0_end = Sec.e0(end);
num.F_ratio = [min(Sec.F(a0)./Sec.Fth(a0)), max(Sec.F(a0)./Sec.Fth(a0))];
num.F_over_P_at_0 = interp1(sg, Sec.F, 0)/Pnom;
R = struct('M', M, 'S', S, 'xc', xc, 'c', c, 'ch', ch, 'sig', sig, 'A0', S.A0, 'd', d, 'sg', sg, 'Sec', Sec, ...
           'Pnom', Pnom, 'xi', xi, 'zz', zz, 'Wv', Wv, 'Wvt', Wvt, 'gv', gv, 'Wc', Wc, 'Wct', Wct, 'num', num);
end

function s = rayEnd(M, xc, c, R)
% largest s for which the effective cross-section stays outside the sponge layers
in = M.input;
lo = [M.x(1) + in.sponge_x, M.y(1) + in.sponge_y, min(M.z) + in.sponge_z];
hi = [M.x(1) + M.Lx - in.sponge_x, M.y(1) + M.Ly - in.sponge_y, max(M.z) - in.sponge_z];
s = inf;
for j = 1:3
    if abs(c(j)) < 1e-12, continue; end
    ext = R*sqrt(max(1 - c(j)^2, 0));
    if c(j) > 0, bnd = hi(j) - ext - xc(j); else, bnd = lo(j) + ext - xc(j); end
    s = min(s, bnd/c(j));
end
end

function a = transverseArea(shape, sig)
[~, ~, a] = transverseProfile(shape, 0, sig);
end
