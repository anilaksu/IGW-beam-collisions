function C = cvTheory(M, h, hz, pm, side, d)
%CVTHEORY  control-volume budget of the theoretical secondary beam of a simulated collision
% Counterpart of controlVolumeBudget for the inviscid theory with the mother waves of the
% simulation (profile and lateral dispersion over the distance d, beamSpectrum): the
% energy transferred by the collision forcing, T, equals the radiated flux of the secondary
% beam (F, since the Coriolis force does no work and the forced response does no mean
% work), and the viscous decay of each radiated component K over its path from the
% collision point to the surface of the control volume |x - xc|, |y - yc| <= h,
% |z - zc| <= hz, or of the box h = [x0 x1 y0 y1 z0 z1] relative to x_c (cvBox.m), 
% exp(-(nu + kappa)|K|^2 s/|Cg|), gives the part of F dissipated inside the control volume.  Returns C.F (radiated flux at the collision, as T), C.frad and C.fdiss
% (fractions of T leaving the control volume and dissipated inside it).
if nargin < 6, d = 2.5; end
[K, W, wgt] = beamSpectrum(M, pm, side, d);
[~, w1] = ttGroupVelocity(M.beam(1).k);  [~, w2] = ttGroupVelocity(M.beam(2).k);  om = w1 + pm*w2;
sg = 1 - 2*strcmp(side, 'dn');
p = (om^2 - 1)./(om*K(3, :)).*W;
e = sg*0.5*real(conj(W).*p).*wgt/(4*pi^2);
if isfield(M.beam(1), 'profile') && ~any(strcmp(M.beam(1).profile, {'gauss', 'sheet'})), e = e*4*pi^2; end
if numel(h) == 1, h = [-h h -h h -hz hz]; end
a = zeros(size(e));  s = a;
for j = 1:numel(e)
    cg = ttGroupVelocity(K(:, j).');  c = cg/norm(cg);
    dl = inf(1, 3);
    for i = 1:3
        if c(i) > 1e-12, dl(i) = h(2*i)/c(i); elseif c(i) < -1e-12, dl(i) = h(2*i - 1)/c(i); end
    end
    s(j) = min(dl);
    a(j) = (M.input.nu + M.input.kappa)*sum(K(:, j).^2)/norm(cg);
end
C.F = sum(e);  C.frad = sum(e.*exp(-a.*s))/C.F;  C.fdiss = 1 - C.frad;
end
