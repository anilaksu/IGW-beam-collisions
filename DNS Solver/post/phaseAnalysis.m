function d = phaseAnalysis(runDir, key)
%PHASEANALYSIS  phase of a simulated secondary beam relative to the theory
% The forcings give both mother waves the phase k_i.(x - x_c) - omega_i t, as the analysis
% does, so the phases Theta of the secondary carriers (Eq. PhaseShift) can be compared
% directly.  W of the secondary beam is taken on its measurement surface (phaseRuns), the
% theoretical field W_th is synthesized there from the radiated spectrum (beamSpectrum),
% and Delta = arg sum W conj(W_th) over the points where |W_th| > 0.2 max|W_th|, for ideal
% beams and for beams dispersed over 2.5 lambda_x.  Theta_th is the phase of the ideal-
% beam solution on its ray at 1, 1.5 and 2 lambda_x from x_c.  key: entry of phaseRuns
% (default: the run name).
M = readRunMeta(runDir);  if nargin < 2, key = M.name; end
[kind, ifreq, pm, side, zoff] = phaseRuns(key);  xc = M.beam(1).xc;
if strcmp(kind, 'plane')
    [X, Y] = ndgrid(M.x, M.y);  P = [X(:), Y(:), (xc(3) + zoff)*ones(numel(X), 1)];
    Wd = interpZ(M, readHarmonic(M.dir, M, 'w', ifreq), xc(3) + zoff);  Wd = Wd(:);
else
    zz = (min(M.z) + 0.6):0.03:(max(M.z) - 0.6 + 1e-9);  th = 2*pi*(0:143)/144;  [TH, ZZ] = ndgrid(th, zz);
    P = [xc(1) + 2.5*cos(TH(:)), xc(2) + 2.5*sin(TH(:)), ZZ(:)];
    o = rbfInterp(M, {readHarmonic(M.dir, M, 'w', ifreq)}, P);  Wd = o{1};
end
X = bsxfun(@minus, P, xc(:).');
d.run = key;  d.surface = kind;  nm = {'tube', 'dispersed'};  dd = {[], 2.5};
for c = 1:2
    [K, W, wg] = beamSpectrum(M, pm, side, dd{c});
    Wt = ttField(K, W, wg, X);  m = abs(Wt) > 0.2*max(abs(Wt));
    s = sum(Wd(m).*conj(Wt(m)));
    d.(['Delta_' nm{c}]) = angle(s)*180/pi;
    d.(['corr_' nm{c}]) = abs(s)/sqrt(sum(abs(Wd(m)).^2)*sum(abs(Wt(m)).^2));
    if c == 1
        [~, j] = max(abs(W).^2.*wg);  Kp = K(:, j);  cg = ttGroupVelocity(Kp);  e = cg/norm(cg);
        Xr = [1.0; 1.5; 2.0]*e;
        d.Theta_th = mod(angle(mean(ttField(K, W, wg, Xr).*exp(-1i*Xr*Kp)))*180/pi, 360);
    end
end
end
