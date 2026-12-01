function R = focusCheck(runDir)
%FOCUSCHECK  cross-section of a single beam at the collision point (focused wave maker)
% Complex amplitude of w on the plane through the collision point normal to the ray,
% A = w exp(-i k.(x - xc))/A0, along the horizontal (zeta) and the vertical-plane (n)
% directions across the ray, against the ideal tube beam A0 g(r/sigma) of its profile (real).
% R.r: distances, R.Azeta, R.An: complex amplitudes, R.ideal.  Compatible with R2015a.
M = readRunMeta(runDir);  b = M.beam(1);  W = readHarmonic(runDir, M, 'w', 0);
ch = b.cg(:)/norm(b.cg);  zt = cross([0; 0; 1], ch);  zt = zt/norm(zt);  n = cross(zt, ch);
[X, Y, Z] = ndgrid(M.x, M.y, M.z);
D = [X(:) - b.xc(1), Y(:) - b.xc(2), Z(:) - b.xc(3)].';
s = ch.'*D;  a = zt.'*D;  c = n.'*D;
sel = abs(s) < 0.06;
Wr = W(:).';  A = Wr(sel).*exp(-1i*(b.k(:).'*D(:, sel)))/b.amp;  a = a(sel);  c = c(sel);
R.r = 0:0.25:1.25;
switch b.profile
    case 'sech', R.ideal = sech(R.r/(0.716*b.sigma));
    case 'supergauss', R.ideal = exp(-(R.r/(pi^0.25*b.sigma)).^4/2);
    otherwise, R.ideal = exp(-R.r.^2/(2*b.sigma^2));
end
R.Azeta = zeros(size(R.r));  R.An = R.Azeta;
for i = 1:numel(R.r)
    j = abs(c) < 0.1 & abs(abs(a) - R.r(i)) < 0.06;  R.Azeta(i) = mean(A(j));
    j = abs(a) < 0.1 & abs(abs(c) - R.r(i)) < 0.06;  R.An(i) = mean(A(j));
end
end
