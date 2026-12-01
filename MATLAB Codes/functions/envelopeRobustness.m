function T = envelopeRobustness(w1, w2, phiObl, ks, shape, nsig)
%ENVELOPEROBUSTNESS  sum-frequency flux of colliding tube beams with non-Gaussian envelopes
% Upward and downward omega1+omega2 flux, normalized by alpha^2 and by the
% flux of the omega1 beam, of two tube beams (omega1/N = w1 upward, omega2/N
% = w2 downward, horizontal angle phiObl, kappa sigma = ks, equal energy
% flux, f = 0) with the transverse profile shape ('gauss', 'sech',
% 'supergauss', same second moment, transverseProfile).  The forcing of the
% vertical-velocity equation is computed on a grid of the collision region
% (collisionForcingW) and radiated with the residues of Appendix D
% (secondaryFarField), i.e. without the closed-form Gaussian spectrum.
if nargin < 6, nsig = 9; end
D = dimensionalSetup(w1*0.01, w2*0.01, phiObl, false, 0, ks);
D.B1.shape = shape;  D.B2.shape = shape;
% equal energy flux: the profile area is the same for both beams
[xb, yb, zb] = collisionBox(D.k1, D.k2, D.sigma, D.xc, nsig, D.res);
R  = collisionForcingW(D.B1, D.B2, xb, yb, zb, D.omega1, D.omega2, D.N, D.rho0, D.g, +1);
Sf = secondaryFarField(xb, yb, zb, R, D.omega1 + D.omega2, D.N, D.rho0, D.g, D.pad);
P1 = beamPower(D.B1, D.N, D.g, D.rho0);  al = D.U0*D.kH/(2*pi*D.N);
T.up = Sf.fluxUp/P1/al^2;  T.dn = -Sf.fluxDn/P1/al^2;
% flux-weighted horizontal direction of the downward beam, from that of the omega1 beam
kap = hypot(Sf.KX, Sf.KY);  e = abs(Sf.Wdn).^2./max(kap, eps);
psi1 = atan2(D.k1(2), D.k1(1));
T.psiDn = angle(sum(e(:).*exp(1i*(atan2(Sf.KY(:), Sf.KX(:)) - psi1))))*180/pi;
end
