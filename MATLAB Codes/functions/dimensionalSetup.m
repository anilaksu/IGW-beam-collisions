function D = dimensionalSetup(omega1, omega2, phiObl, quick, f, kapSig)
%DIMENSIONALSETUP  dimensional configuration of the two colliding tube beams
% f: Coriolis parameter (default 0.00012 rad/s, f/N = 0.012); use f = 0 for
% the non-rotating vertical-velocity solution; kapSig: optional beam width
% kappa*sigma (default 6.81)
if nargin < 5, f = 0.00012; end
D.omega1 = omega1;  D.omega2 = omega2;  D.N = 0.01;  D.f = f;
D.kH = 7.17;  D.sigma = 0.95;  D.rho0 = 1000;  D.g = 9.81;  D.U0 = 1;  D.nColl = 100;
if nargin >= 6, D.sigma = kapSig/D.kH; end
D.nsig = 9;  D.res = 0.8;  D.pad = 6;
if quick, D.nsig = 6; D.res = 1.0; D.pad = 3; end
kz = getkz(omega1, D.N, D.f, 0, D.kH);                  % < 0: beam 1 upward
D.k1 = [0, D.kH, kz];  D.lambda = 2*pi/norm(D.k1);
[cx, cy, cz] = groupVelocity(D.N, D.f, 0, D.kH, kz);
xi = [cx cy cz]/norm([cx cy cz]);  D.xc = D.nColl*D.lambda*xi;
D.B1 = envelopeProfile(D.sigma, omega1, D.f, D.N, D.rho0, D.g, D.k1, [cx cy cz], [0 0 0], D.U0);
k2x = D.kH*sin(phiObl);  k2y = D.kH*cos(phiObl);
D.k2 = [k2x, k2y, -getkz(omega2, D.N, D.f, k2x, k2y)];  % > 0: beam 2 downward
[cx, cy, cz] = groupVelocity(D.N, D.f, D.k2(1), D.k2(2), D.k2(3));
xi2 = [cx cy cz]/norm([cx cy cz]);
if abs(xi2(2)) > 1e-10, L = D.xc(2)/xi2(2); else, L = D.xc(3)/xi2(3); end
x0 = D.xc - L*xi2;
A2 = equalFluxAmplitude(omega1, omega2, D.N);          % equal energy flux of the two beams
D.B2 = envelopeProfile(D.sigma, omega2, D.f, D.N, D.rho0, D.g, D.k2, [cx cy cz], x0, A2*D.U0);
end
