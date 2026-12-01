function d = conicalHeadon(runDir)
%CONICALHEADON  conical sum-frequency waves of the head-on collision: simulation vs. theory
% Vertical energy flux through the planes 0.3 <= |z - z_c| <= 2.4 below and above the
% collision (mean over z_c - z >= 1.35, where the forced response has decayed), azimuthal
% distribution dF/dpsi of the downward flux on z = z_c - 1.8 from the spectra of p and w,
% and the tube-beam solution for ideal and for laterally dispersed beams; fluxes
% normalized by alpha^2 P1 of the measured omega1 beam.
M = readRunMeta(runDir);  b1 = M.beam(1);  b2 = M.beam(2);  xc = b1.xc;  k1 = b1.k;  k2 = b2.k;
[P1, ~, A1] = beamMeasure(M, fluxVector(M, 0), b1);  P2 = beamMeasure(M, fluxVector(M, 1), b2);
zs = 0.3:0.15:2.41;  [dn, up] = fluxProfile(M, 2, zs);
T = ttSecondaryFlux(k1, k2, b1.amp, b2.amp, b1.sigma, +1, 721, 3000);  Pn = ttTubePower(k1, b1.amp, b1.sigma);
[B1, a1] = ttWidthMatrix(k1, b1.sigma, b1.distance);  [B2, a2] = ttWidthMatrix(k2, b2.sigma, b2.distance);
Td = ttSecondaryFluxGeneral(k1, k2, b1.amp*a1, b2.amp*a2, B1, B2, +1, 721, 3000);
nrm = A1^2*P1;  sel = zs >= 1.35 - 1e-9;  Fdn = mean(dn(sel));  noise = max(abs(up(zs >= 1.79)));
[~, w, p] = planeFlux(M, 2, xc(3) - 1.8);
[KX, KY] = ndgrid([0:ceil(M.Nx/2) - 1, -floor(M.Nx/2):-1]/M.Lx, [0:ceil(M.Ny/2) - 1, -floor(M.Ny/2):-1]/M.Ly);
q = max(-0.5*real(fft2(p).*conj(fft2(w))), 0);
edges = linspace(-180, 180, 73);  [~, bin] = histc(atan2(KY(:), KX(:))*180/pi, edges);  bin(bin == 73) = 72;
h = accumarray(bin(bin > 0), q(bin > 0), [72 1]);
d.run = M.name;  d.zs = zs;  d.F_dn = dn;  d.F_up = up;  d.Fn_dn = Fdn/nrm;
d.Fn_dn_spread = (max(dn(sel)) - min(dn(sel)))/Fdn;  d.Fn_noise = noise/nrm;  d.Fn_up_max_far = noise/nrm;
d.Fn_th_dn = T.dn/(b1.amp^2*Pn);  d.Fn_th_up = T.up/(b1.amp^2*Pn);  d.P1_over_nominal = P1/Pn;  d.A1 = A1;  d.P2_over_P1 = P2/P1;
d.psi_bins = 0.5*(edges(1:end-1) + edges(2:end));  d.dFdpsi = (h/max(h)).';
d.psi_th = T.psi*180/pi;  d.dFdpsi_th = T.dFdn/max(T.dFdn);
d.Fn_thd_dn = Td.dn/(b1.amp^2*Pn);  d.Fn_thd_up = Td.up/(b1.amp^2*Pn);  d.dFdpsi_thd = Td.dFdn/max(Td.dFdn);
end
