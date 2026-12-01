function B = envelopeProfile(sigma, omega, f, N, rho0, g, k, cg, x0, A0)
%ENVELOPEPROFILE  Gaussian tube beam (structure with wavevector, polarization, envelope)
% Gaussian tube beam uniform along its group velocity:
%   w = A0 exp(-r_perp^2/(2 sigma^2)) exp(i k.(x - x0))
B.k = k(:).';  B.omega = omega;  B.sigma = sigma;  B.x0 = x0(:).';  B.A0 = A0;
B.cg = cg(:).';  B.xi = B.cg/norm(B.cg);
[B.pu, B.pv, B.pp, B.pr] = igwPolarization(k(1), k(2), k(3), omega, N, f, rho0, g, 1);
end
