function [box, fV] = cvBox(M, nsig, h)
%CVBOX  control volume around the collision point that keeps the wave makers outside
% Returns the box [x0 x1 y0 y1 z0 z1], relative to the collision point x_c, of the control
% volume of Eqs. CVBudget-CVTotal for a simulated collision (M = readRunMeta(runDir)):
% the box contains as much of the collision region as possible, measured by the overlap
% weight exp(-r_1^2/sigma^2 - r_2^2/sigma^2) of the two nominal tube beams (r_i: distance
% from the ray of beam i), and does not intersect the effective forcing region of either
% wave maker, |G_i| >= exp(-nsig^2/2), i.e. the ellipsoid
%   (xi'/sigma_xi)^2 + (zeta'/sigma_zeta)^2 + (z'/sigma_z)^2 < nsig^2
% about the centre x_i of the forcing region (Eq. FocusedRegion; sigma_zeta = sigma
% (1 + (d/L_d)^2)^(1/2), the half-width of |exp(-zeta'^2/2q_i)|).  For nsig = 2 the ellipsoid
% contains 95% of the integral of G_i^2.  The box is grown face by face from a cube of
% half-width 0.3 lambda_x in steps of 2h, keeping each step that increases the captured
% overlap weight by more than its volume times 2e-4.  fV: fraction of the overlap weight
% inside the box.  Lengths in lambda_x.  Compatible with MATLAB R2015a and Octave.
if nargin < 2, nsig = 2; end
if nargin < 3, h = 0.05; end
in = M.input;  xc = M.beam(1).xc(:).';  lim = [3.5 3.5 3.0];  pen = 2e-4;
gx = -lim(1):h:lim(1);  gy = -lim(2):h:lim(2);  gz = -lim(3):h:lim(3);
[X, Y, Z] = ndgrid(gx, gy, gz);
W = ones(size(X));  E = false(size(X));
for ib = 1:2
    b = M.beam(ib);  k = b.k(:).';  e = b.cg(:).'/norm(b.cg);  sg = b.sigma;
    pr = X*e(1) + Y*e(2) + Z*e(3);
    W = W.*exp(-(X.^2 + Y.^2 + Z.^2 - pr.^2)/sg^2);
    kh = hypot(k(1), k(2));  xi = [k(1) k(2) 0]/kh;  eta = [-xi(2) xi(1) 0];
    key = sprintf('beam%d_', ib);
    sx = getnum(in, [key 'pedal_sx'], sg);  sz = getnum(in, [key 'pedal_sz'], sg);
    d = getnum(in, [key 'distance'], 3);  Ld = kh*sg^2/cos(asin(b.omega));
    se = sg;  if getnum(in, [key 'focus'], 0), se = sg*sqrt(1 + (d/Ld)^2); end
    c = b.xg(:).' - xc;  RX = X - c(1);  RY = Y - c(2);  RZ = Z - c(3);
    q = ((RX*xi(1) + RY*xi(2))/sx).^2 + ((RX*eta(1) + RY*eta(2))/se).^2 + (RZ/sz).^2;
    E = E | (q < nsig^2);
end
SW = prefix(W);  SE = prefix(double(E));  Wt = sum(W(:));
n = [numel(gx) numel(gy) numel(gz)];  c0 = round((n + 1)/2);  m = round(0.3/h);
I = [c0(1) - m, c0(1) + m, c0(2) - m, c0(2) + m, c0(3) - m, c0(3) + m];   % inclusive indices
if boxsum(SE, I) > 0, error('cvBox: the forcing regions reach the collision point'); end
vol = @(I) (I(2) - I(1))*(I(4) - I(3))*(I(6) - I(5))*h^3;
obj = @(I) boxsum(SW, I)/Wt - pen*vol(I);
while true
    o0 = obj(I);  best = [];  ob = -Inf;
    for f = 1:6
        J = I;  J(f) = J(f) + 2*(2*mod(f, 2) - 1)*(-1);       % odd f: lower bound down, even f: upper bound up
        if any(J([1 3 5]) < 1) || any(J([2 4 6]) > n), continue; end
        if boxsum(SE, J) > 0, continue; end
        o = obj(J);
        if o > o0 + 1e-6 && o > ob, ob = o;  best = J; end
    end
    if isempty(best), break; end
    I = best;
end
box = [gx(I(1)) gx(I(2)) gy(I(3)) gy(I(4)) gz(I(5)) gz(I(6))];
fV = boxsum(SW, I)/Wt;
end

function S = prefix(A)
S = zeros(size(A) + 1);  S(2:end, 2:end, 2:end) = cumsum(cumsum(cumsum(A, 1), 2), 3);
end

function s = boxsum(S, I)
i0 = I(1);  i1 = I(2) + 1;  j0 = I(3);  j1 = I(4) + 1;  k0 = I(5);  k1 = I(6) + 1;
s = S(i1, j1, k1) - S(i0, j1, k1) - S(i1, j0, k1) - S(i1, j1, k0) + S(i0, j0, k1) + S(i0, j1, k0) + S(i1, j0, k0) - S(i0, j0, k0);
end

function v = getnum(in, f, v0)
v = v0;
if isfield(in, f), v = in.(f);  if ischar(v), v = str2double(v); end, end
end
