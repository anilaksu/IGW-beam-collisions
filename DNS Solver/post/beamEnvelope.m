function q = beamEnvelope(b, X)
%BEAMENVELOPE  nominal mother wave A g exp(i k.X) at the points X (M x 3, relative to xc)
% with the transverse profile of the beam (Gaussian, sech, super-Gaussian, sheet-like)
E = profileEnvelope(b.k, b.sigma, 'gauss', [], 16);
if strcmp(b.profile, 'sheet')
    g = exp(-(X*E.eta(:)).^2/(2*b.sigma^2) - (X*E.zeta(:)).^2/(2*b.sigma_h^2));
else
    r = sqrt(max(sum(X.^2, 2) - (X*E.xi(:)).^2, 0));  g = transverseProfile(b.profile, r, b.sigma);
end
q = b.amp*g.*exp(1i*X*b.k(:));
end
