function D = motherWavesDispersion(runDir)
%MOTHERWAVESDISPERSION  lateral dispersion of a simulated mother wave from its wave maker to
% the collision region, simulation vs. theory.  On lines through the ray axis along the
% horizontal direction across the ray (zeta, rayFrame), at the distances s along the ray from
% the collision point x_c, from the centre of the wave maker (s = -d) to the end of the ray:
% horizontal rms width of |W| (sigma_eff, from the second moment of |W|^2, sigma_eff = sigma
% for the ideal tube) and axial amplitude |W(0)|/A0, for the simulation, the focused beam of
% the theory (waist at x_c), the same beam generated without focusing (waist at the wave
% maker, q = sigma^2 + i omega_zz (s + d)/|Cg|) and the non-dispersive tube beam.  The focused
% beam of the theory starts at the centre of the wave maker; the generated beam (w_gen, a_gen)
% instead superposes the contributions of the whole forcing region, Eq. ForcingEnvelope: the
% forcing at s' has the fixed transverse profile of the focused wave maker, complex width
% q_i = sigma^2 - i omega_zz d/|Cg|, and the longitudinal Gaussian weight of width sigma_s
% along the ray (pedal widths sigma_xi, sigma_z), and disperses over s - s' to the point s,
%   A_gen(s, zeta) ~ int_{s' <= s} w(s') (sigma^2/q)^(1/2) exp(-zeta^2/2q) ds',
%   q = q_i + i omega_zz (s - s')/|Cg|,
% normalized to the focused beam downstream of the forcing region.
% Gaussian beams only.  Compatible with MATLAB R2015a and Octave.
M = readRunMeta(runDir);  S = singleBeamTheory(M);  sig = S.sig;  d = S.d;  c = S.c;  xc = S.xc;
send = 2.9;  sg = (-d):0.1:(send + 1e-9);  z = linspace(-3.5*sig, 3.5*sig, 141);
W = readHarmonic(M.dir, M, 'w', 0);
[P, Sg, Zg] = deal([]);
for j = 1:numel(sg)
    Pj = bsxfun(@plus, xc(:).' + sg(j)*c(:).', z(:)*S.ey(:).');
    P = [P; Pj];  Sg = [Sg; sg(j)*ones(numel(z), 1)];  Zg = [Zg; z(:)]; %#ok<AGROW>
end
o = rbfInterp(M, {W}, P);  Wn = reshape(o{1}, numel(z), numel(sg));
Wf = reshape(S.theory(P, 'dispersive'), numel(z), numel(sg));
qu = sig^2 + 1i*S.wzz*(Sg + d)/S.Cg;
Wu = reshape(S.A0*sqrt(sig^2./qu).*exp(-Zg.^2./(2*qu)).*exp(-S.decay*Sg), numel(z), numel(sg));
% generated beam: superposition over the forcing region
in = M.input;  sx = sig;  sz = sig;
if isfield(in, 'beam1_pedal_sx'), sx = in.beam1_pedal_sx; end
if isfield(in, 'beam1_pedal_sz'), sz = in.beam1_pedal_sz; end
th = asin(abs(c(3)));  sgs = 1/sqrt(cos(th)^2/sx^2 + sin(th)^2/sz^2);   % forcing width along the ray
b = S.wzz/S.Cg;  qi = sig^2 - 1i*b*d;  sp = (-d - 5*sgs):0.01:(send + 1e-9);
wgt = exp(-(sp + d).^2/(2*sgs^2))/(sqrt(2*pi)*sgs);
Wg = zeros(numel(z), numel(sg));
for j = 1:numel(sg)
    m = sp <= sg(j);  q = qi + 1i*b*(sg(j) - sp(m));
    Wg(:, j) = S.A0*exp(-S.decay*sg(j))*0.01*(exp(-z(:).^2*(1./(2*q)))*(sqrt(sig^2./q).*wgt(m)).');
end
wid = @(F) sqrt(2*trapz(z, bsxfun(@times, z(:).^2, abs(F).^2))./trapz(z, abs(F).^2))/sig;
i0 = find(abs(z) == min(abs(z)), 1);  amp = @(F) abs(F(i0, :))/S.A0;
D = struct('s', sg, 'sig', sig, 'd', d, 'omega', S.om, 'L_d', sig^2*S.Cg/abs(S.wzz), ...
           'w_num', wid(Wn), 'w_foc', wid(Wf), 'w_unf', wid(Wu), 'a_num', amp(Wn), 'a_foc', amp(Wf), ...
           'a_unf', amp(Wu), 'a_tube', exp(-S.decay*sg), 'w_gen', wid(Wg), 'a_gen', amp(Wg), 'sigma_s', sgs, ...
           'R', 1/(norm(S.k)*sig));
end
