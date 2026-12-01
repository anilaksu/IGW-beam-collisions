function F = evalBeam(B, X, Y, Z, wantGrad)
%EVALBEAM  complex fields (and envelope gradient) of a tube beam
% Tube beam uniform along its group velocity, w = A0 g(r) exp(i k.(x - x0)),
% with the transverse profile g(r) of B.shape (default 'gauss'):
%   'gauss'      g = exp(-r^2/(2 sigma^2))
%   'sech'       g = sech(r/a)
%   'supergauss' g = exp(-(r/b)^4/2)
% with the scales a, b of transverseProfile (same second moment of g^2 as
% the Gaussian of width sigma).
dX = X - B.x0(1);  dY = Y - B.x0(2);  dZ = Z - B.x0(3);
s  = dX*B.xi(1) + dY*B.xi(2) + dZ*B.xi(3);
rx = dX - s*B.xi(1);  ry = dY - s*B.xi(2);  rz = dZ - s*B.xi(3);
if ~isfield(B, 'shape'), B.shape = 'gauss'; end
[g, h] = transverseProfile(B.shape, sqrt(rx.^2 + ry.^2 + rz.^2), B.sigma);   % h = -g'/(g r)
A  = B.A0*g.*exp(1i*(B.k(1)*dX + B.k(2)*dY + B.k(3)*dZ));
F.W = A;  F.U = B.pu*A;  F.V = B.pv*A;  F.P = B.pp*A;  F.Rho = B.pr*A;
if wantGrad
    F.Ax = A.*(1i*B.k(1) - rx.*h);
    F.Ay = A.*(1i*B.k(2) - ry.*h);
    F.Az = A.*(1i*B.k(3) - rz.*h);
end
end
