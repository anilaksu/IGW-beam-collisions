function [P, w, eta, yl] = discQuad(xc, c, s0, R, nr, nth)
%DISCQUAD  quadrature on the disc r <= R normal to the ray c, centred at xc + s0 c
% Gauss-Legendre in r times the trapezoidal rule in the angle; returns the points
% (M x 3), the weights and the in-plane coordinates eta (along n) and y' (along eh).
if nargin < 5, nr = 16; end
if nargin < 6, nth = 48; end
[ey, n] = rayFrame(c);
[g, wg] = gaussLegendre(nr);
rr = 0.5*R*(g + 1);  wr = 0.5*R*wg.*rr;
th = 2*pi*(0:nth - 1)/nth;  wt = 2*pi/nth;
[RR, TT] = ndgrid(rr, th);  W = wr(:)*(wt*ones(1, nth));
eta = RR(:).*cos(TT(:));  yl = RR(:).*sin(TT(:));  w = W(:);
P = bsxfun(@plus, xc(:).' + s0*c(:).', eta*n + yl*ey);
end

function [x, w] = gaussLegendre(n)
b = (1:n - 1)./sqrt(4*(1:n - 1).^2 - 1);  [V, D] = eig(diag(b, 1) + diag(b, -1));
[x, o] = sort(diag(D));  w = 2*V(1, o).'.^2;
end
