function P = beamPower(B, N, g, rho0)
%BEAMPOWER  energy flux carried by a tube beam (Gaussian unless B.shape is set)
E = rho0/4*(abs(B.pu)^2 + abs(B.pv)^2 + 1) + g^2/(4*rho0*N^2)*abs(B.pr)^2;
if isfield(B, 'shape'), [~, ~, area] = transverseProfile(B.shape, 0, B.sigma); else, area = pi*B.sigma^2; end
P = E*norm(B.cg)*area*abs(B.A0)^2;
end
