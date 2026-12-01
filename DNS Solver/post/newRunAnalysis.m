function d = newRunAnalysis(runDir, tg)
%NEWRUNANALYSIS  secondary beam of one of the additional collisions: simulation vs. theory
% tg: target struct with fields
%   ifreq  harmonic index of the secondary frequency (0-based, as in the file names)
%   pm     +1 (sum) or -1 (difference frequency)
%   side   'up' or 'dn' (secondary beam of the theory)
%   surf   'plane': vertical flux through the planes z = +-zs (zs: tg.at), or
%          'cyl': radial flux through the vertical cylinders r = R about x_c (R: tg.at)
% The mother waves are measured just before the collision (beamMeasure: power P_i, width
% sigma_i, amplitude A_i of the tube beam with that power, with rotation).  Theory: rotating
% tube-beam solution (ttSecondaryFluxRot) for (i) the nominal ideal tube beams, (ii) the
% nominal beams dispersed laterally over the distance from their wave makers (unless the
% wave makers are focused at the collision point), (iii) ideal tubes with the measured
% widths and amplitudes.  Fluxes are normalized by A1^2 P1 (alpha = A1/(N lambda_x)).
% The simulated flux is also extrapolated back to the collision region with the viscous
% decay exp(-(nu + kappa)|K|^2 t) of the radiated spectrum over the travel time t from the
% collision point to the measurement surface.  Phase: Delta = arg sum W conj(W_th) on the
% measurement surface (W_th synthesized from the radiated spectrum of the theory for the
% beams of (ii), or (i) for focused wave makers), so that Theta_DNS = Theta_th + Delta.
% Horizontal velocity on the cylinders from the stored harmonic, or from p (uvFromP) when
% only w and p are stored.  Compatible with MATLAB R2015a and Octave.
M = readRunMeta(runDir);  b1 = M.beam(1);  b2 = M.beam(2);  f = M.f;  xc = b1.xc(:);
foc = isfield(M.input, 'beam1_focus') && M.input.beam1_focus == 1;
[P1, s1] = beamMeasure(M, fluxVector(M, 0), b1, -0.6*b1.sigma/0.75, 0.4, 3.3*b1.sigma);
[P2, s2] = beamMeasure(M, fluxVector(M, 1), b2, -0.6*b2.sigma/0.75, 0.4, 3.3*b2.sigma);
A1 = sqrt(P1/ttTubePower(b1.k, 1, s1, f));  A2 = sqrt(P2/ttTubePower(b2.k, 1, s2, f));
om = M.omegas(tg.ifreq + 1);  nm = tg.side;  pm = tg.pm;
% ---- theory
th = struct();  np = 721;  nk = 2000;
Pn = ttTubePower(b1.k, b1.amp, b1.sigma, f);
T = ttSecondaryFluxRot(b1.k, b2.k, b1.amp, b2.amp, ttWidthMatrix(b1.k, b1.sigma, [], f), ttWidthMatrix(b2.k, b2.sigma, [], f), pm, f, np, nk);
th.ideal = T.(nm)/(b1.amp^2*Pn);  th.psi_ideal = T.(['psi' upper(nm(1)) nm(2)]);  th.ph_ideal = T.(['ph' upper(nm(1)) nm(2)]);
th.other_ideal = T.(otherSide(nm))/(b1.amp^2*Pn);
if foc
    dd = [];  th.disp = th.ideal;  Td = T;
else
    dd = b1.distance;
    [B1, a1] = ttWidthMatrix(b1.k, b1.sigma, b1.distance, f);  [B2, a2] = ttWidthMatrix(b2.k, b2.sigma, b2.distance, f);
    Td = ttSecondaryFluxRot(b1.k, b2.k, b1.amp*a1, b2.amp*a2, B1, B2, pm, f, np, nk);
    th.disp = Td.(nm)/(b1.amp^2*Pn);
end
th.psi_disp = Td.(['psi' upper(nm(1)) nm(2)]);  th.other_disp = Td.(otherSide(nm))/(b1.amp^2*Pn);
Tm = ttSecondaryFluxRot(b1.k, b2.k, A1, A2, ttWidthMatrix(b1.k, s1, [], f), ttWidthMatrix(b2.k, s2, [], f), pm, f, np, nk);
th.measured = Tm.(nm)/(A1^2*P1);
% spectrum of the beams of (ii) (or (i)) for the phase and the viscous decay
if foc
    [~, S] = ttSecondaryFluxRot(b1.k, b2.k, b1.amp, b2.amp, ttWidthMatrix(b1.k, b1.sigma, [], f), ttWidthMatrix(b2.k, b2.sigma, [], f), pm, f, 361, 1500);
else
    [~, S] = ttSecondaryFluxRot(b1.k, b2.k, b1.amp*a1, b2.amp*a2, B1, B2, pm, f, 361, 1500);
end
S = S.(nm);  K = S.K;  kap2 = K(1, :).^2 + K(2, :).^2;  K2 = kap2 + K(3, :).^2;
cgz = abs(K(3, :).*kap2*(1 - f^2)./(om*K2.^2));  cgh = abs(K(3, :)).^2.*sqrt(kap2)*(1 - f^2)./(om*K2.^2);
dFk = abs(S.W).^2.*S.wgt.*(1 - om^2)./(om*abs(K(3, :)));  nu2 = M.input.nu + M.input.kappa;
% ---- simulation
W = readHarmonic(M.dir, M, 'w', tg.ifreq);  Ph = readHarmonic(M.dir, M, 'p', tg.ifreq);
F = zeros(size(tg.at));  dec = F;
switch tg.surf
    case 'plane'
        sg = 1 - 2*strcmp(nm, 'dn');
        for i = 1:numel(tg.at)
            q = 0.5*real(interpZ(M, Ph, xc(3) + sg*tg.at(i)).*conj(interpZ(M, W, xc(3) + sg*tg.at(i))));
            F(i) = sg*sum(q(:))*M.dA;
            dec(i) = sum(dFk.*exp(-nu2*K2.*tg.at(i)./cgz))/sum(dFk);
        end
        Fo = zeros(size(tg.at));                       % opposite side (reference / detection level)
        for i = 1:numel(tg.at)
            q = 0.5*real(interpZ(M, Ph, xc(3) - sg*tg.at(i)).*conj(interpZ(M, W, xc(3) - sg*tg.at(i))));
            Fo(i) = -sg*sum(q(:))*M.dA;
        end
        z0 = xc(3) + sg*mean(tg.at);
        [d.psi_dns, d.psi_peak] = fluxDirection(M, tg.ifreq, z0);
        if sg > 0      % fluxDirection weights the downward flux; mirror for an upward beam
            [~, w0, p0] = planeFlux(M, tg.ifreq, z0);  [KX, KY] = ndgrid(fftk(M.Nx, M.Lx), fftk(M.Ny, M.Ly));
            q = max(0.5*real(fft2(p0).*conj(fft2(w0))), 0);  d.psi_dns = angle(sum(q(:).*exp(1i*atan2(KY(:), KX(:)))))*180/pi;
        end
        [X, Y] = ndgrid(M.x, M.y);  Pt = [X(:), Y(:), z0*ones(numel(X), 1)];
        Wd = interpZ(M, W, z0);  Wd = Wd(:);
    case 'cyl'
        if exist(fullfile(M.dir, sprintf('harm_u_%d.c128', tg.ifreq)), 'file')
            I = {readHarmonic(M.dir, M, 'u', tg.ifreq), readHarmonic(M.dir, M, 'v', tg.ifreq), Ph};  d.uv = 'stored';
        else
            [U, V] = uvFromP(M, Ph, om);  I = {U, V, Ph};  d.uv = 'from p';
        end
        thc = 2*pi*(0:143)/144;  ps = F;
        for i = 1:numel(tg.at)
            fl = cylinderFlux(M, I, xc, tg.at(i), tg.ifreq);  F(i) = sum(fl(:));
            prof = max(sum(fl, 2), 0);  [~, j] = max(prof);  lobe = abs(angle(exp(1i*(thc(:) - thc(j))))) <= 30*pi/180;
            ps(i) = angle(sum(prof(lobe).*exp(1i*thc(lobe(:)).')))*180/pi;
            dec(i) = sum(dFk.*exp(-nu2*K2.*tg.at(i)./cgh))/sum(dFk);
        end
        d.psi_dns = mean(ps);  d.psi_peak = ps;
        zz = (min(M.z) + M.input.sponge_z):0.03:(max(M.z) - M.input.sponge_z + 1e-9);
        [TH, ZZ] = ndgrid(thc, zz);  R0 = mean(tg.at);
        Pt = [xc(1) + R0*cos(TH(:)), xc(2) + R0*sin(TH(:)), ZZ(:)];
        o = rbfInterp(M, {W}, Pt);  Wd = o{1};
end
Wt = ttField(K, S.W, S.wgt, bsxfun(@minus, Pt, xc.'));  m = abs(Wt) > 0.2*max(abs(Wt));
c = sum(Wd(m).*conj(Wt(m)));
d.Delta = angle(c)*180/pi;  d.corr = abs(c)/sqrt(sum(abs(Wd(m)).^2)*sum(abs(Wt(m)).^2));
d.Theta_th = Td.(['ph' upper(nm(1)) nm(2)]);  d.Theta_dns = d.Theta_th + d.Delta;
% ---- summary
nrm = A1^2*P1;
d.run = M.name;  d.side = nm;  d.pm = pm;  d.omega = om;  d.surf = tg.surf;  d.at = tg.at;  d.focused = foc;
d.P1_nom = P1/ttTubePower(b1.k, b1.amp, b1.sigma, f);  d.P2_nom = P2/ttTubePower(b2.k, b2.amp, b2.sigma, f);
d.sigma = [s1 s2];  d.A = [A1 A2];  d.Fn = F/nrm;  d.Fn_mean = mean(F)/nrm;  d.Fn0 = F./dec/nrm;  d.Fn0_mean = mean(F./dec)/nrm;
d.decay = dec;  d.th = th;
if strcmp(tg.surf, 'plane'), d.Fn_other = Fo/nrm; else, d.Fn_other = NaN; end
end

function s = otherSide(n)
if strcmp(n, 'up'), s = 'dn'; else, s = 'up'; end
end

function k = fftk(n, L)
k = [0:ceil(n/2) - 1, -floor(n/2):-1].'/L;
end
