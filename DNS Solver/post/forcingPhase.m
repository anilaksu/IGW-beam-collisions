function d = forcingPhase(runDir, ph)
%FORCINGPHASE  phase shift of a simulated secondary beam relative to the simulated forcing
% The theory gives the phase Theta of each radiated component K relative to the forcing at
% the same K (Eq. PhaseShift).  The simulated mother waves are not the nominal beams, so
% the forcing that acts differs from the nominal one by a phase that depends on K.  The
% phase of the simulated field relative to the theory, R(K) = W_DNS(K)/W_th(K), is
% corrected by that of the simulated forcing relative to the nominal forcing,
% G(K) = Fhat_DNS(K)/Fhat_nom(K), Fhat the transform over the collision region of W1 W2
% (sum) or W1 W2* (difference):  Delta_sec = arg sum wgt R/G/|R/G|, and the simulated phase
% shift is Theta_th + Delta_sec.  Sum-frequency beams: R from the 2-D spectra on the plane
% of phaseAnalysis (weights |W_DNS|^2); difference-frequency beams: R = Delta_tube of
% phaseAnalysis and G averaged over the radiated spectrum (weights |W|^2 wgt).
% ph: result of phaseAnalysis for the same run and key.
M = readRunMeta(runDir);  [kind, ~, pm, side, zoff] = phaseRuns(ph.run);
b1 = M.beam(1);  xc = b1.xc;
if strcmp(kind, 'plane')
    kx = 2*pi*[0:ceil(M.Nx/2) - 1, -floor(M.Nx/2):-1]/M.Lx;  [KX, KY] = ndgrid(kx, kx);
    shift = exp(1i*(KX*(M.x(1) - xc(1)) + KY*(M.y(1) - xc(2))));
    Wd = fft2(interpZ(M, readHarmonic(M.dir, M, 'w', 2), xc(3) + zoff)).*shift;
    [X, Y] = ndgrid(M.x - xc(1), M.y - xc(2));
    [K, W, wg] = beamSpectrum(M, +1, side);
    Wth = fft2(reshape(ttField(K, W, wg, [X(:), Y(:), zoff*ones(numel(X), 1)]), size(X))).*shift;
    m = abs(Wth).^2 > 0.02*max(abs(Wth(:)).^2);
    [~, w1] = ttGroupVelocity(b1.k);  [~, w2] = ttGroupVelocity(M.beam(2).k);  om = w1 + w2;
    kh = hypot(KX(m), KY(m));  Kz = kh*sqrt(1 - om^2)/om*(1 - 2*strcmp(side, 'up'));
    G = forcingRatio(M, +1, [KX(m).'; KY(m).'; Kz.']);  R = Wd(m)./Wth(m);  q = abs(Wd(m)).^2;
    phz = @(z) angle(sum(q.*z./abs(z)))*180/pi;
    d.Delta_R = phz(R);  d.Delta_F = phz(G);  d.Delta_sec = phz(R./G);  d.method = 'plane spectra';
else
    [K, W, wg] = beamSpectrum(M, pm, side);
    q = abs(W).^2.*wg;  [~, o] = sort(q, 'descend');  j = o(1:min(800, numel(o)));
    G = forcingRatio(M, pm, K(:, j));
    d.Delta_R = ph.Delta_tube;  d.Delta_F = angle(sum(q(j).'.*G./abs(G)))*180/pi;
    d.Delta_sec = mod(ph.Delta_tube - d.Delta_F + 180, 360) - 180;  d.method = 'theory spectrum';
end
d.run = ph.run;  d.Theta_th = ph.Theta_th;  d.corr_tube = ph.corr_tube;  d.Theta_dns = mod(ph.Theta_th + d.Delta_sec, 360);
end

function G = forcingRatio(M, pm, K)
% G(K) = Fhat_DNS(K)/Fhat_nom(K) over the box |x - x_c| <= 2.2 for the wavevectors K (3 x n)
b1 = M.beam(1);  b2 = M.beam(2);  xc = b1.xc;  BOX = 2.2;
ix = find(abs(M.x - xc(1)) <= BOX);  iy = find(abs(M.y - xc(2)) <= BOX);  iz = find(abs(M.z - xc(3)) <= BOX);
[X, Y, Z] = ndgrid(M.x(ix) - xc(1), M.y(iy) - xc(2), M.z(iz) - xc(3));  P = [X(:), Y(:), Z(:)];
w1 = readHarmonic(M.dir, M, 'w', 0);  w2 = readHarmonic(M.dir, M, 'w', 1);  w1 = w1(ix, iy, iz);  w2 = w2(ix, iy, iz);
if pm < 0, w2 = conj(w2); end
zw = trapWeights(M.z);  dV = repmat(reshape(zw(iz), 1, 1, []), numel(ix), numel(iy));
n2 = beamEnvelope(b2, P);  if pm < 0, n2 = conj(n2); end
fd = w1(:).*w2(:).*dV(:);  fn = beamEnvelope(b1, P).*n2.*dV(:);
G = zeros(size(K, 2), 1);
for m = 1:100:size(K, 2)
    j = m:min(m + 99, size(K, 2));  E = exp(-1i*P*K(:, j));
    G(j) = (fd.'*E)./(fn.'*E);
end
end

function w = trapWeights(z)
w = zeros(size(z));  dz = diff(z);  w(1:end-1) = w(1:end-1) + 0.5*dz;  w(2:end) = w(2:end) + 0.5*dz;
end
