function T = forcingCheck(runsDir, names)
%FORCINGCHECK  simulated vs nominal collision forcing at the radiated wavevectors
% For each simulated collision, the transform over the collision region of W1 W2 (sum) or
% W1 W2* (difference), built from the simulated time-harmonic mother waves, is divided by
% that of the nominal (ideal Gaussian) tubes, G(K) = Fhat_DNS(K)/Fhat_nom(K), at the
% radiated wavevectors K of the tube-beam solution.  Since the radiated flux is quadratic in
% the forcing, the ratio of the flux-weighted means of |Fhat_DNS|^2 and |Fhat_nom|^2 over
% the radiated spectrum is the ratio of the flux the simulated forcing radiates to that of the
% nominal forcing, and the phase of the weighted sum of Fhat_DNS conj(Fhat_nom) the phase of
% the simulated forcing.  Box |x - x_c| <= 2.5 lambda_x around the collision point.
%   T: rows [|G|^2 (flux-weighted), arg G (deg), |G|^2 at the carrier]
T = zeros(numel(names), 3);
for n = 1:numel(names)
    M = readRunMeta(fullfile(runsDir, names{n}));
    switch names{n}(5)
        case {'A', 'B'}, pm = +1;  side = 'dn';
        case 'U',        pm = -1;  side = 'up';
        otherwise,       pm = -1;  side = 'dn';
    end
    [K, W, wg] = beamSpectrum(M, pm, side);
    q = abs(W).^2.*wg;  [~, o] = sort(q, 'descend');  j = o(1:min(1500, numel(o)));
    k0 = M.beam(1).k(:) + pm*M.beam(2).k(:);
    [Fd, Fn] = forcingRatioBox(M, pm, [K(:, j), k0], 2.5);
    wq = q(j)/sum(q(j));  fd = Fd(1:end-1);  fn = Fn(1:end-1);
    T(n, :) = [sum(wq(:).*abs(fd(:)).^2)/sum(wq(:).*abs(fn(:)).^2), angle(sum(wq(:).*fd(:).*conj(fn(:))))*180/pi, abs(Fd(end)/Fn(end))^2];
    fprintf('    %-14s |G|^2 = %.3f (carrier %.3f), arg G = %6.1f deg\n', names{n}, T(n, 1), T(n, 3), T(n, 2));
end
end

function [Fd, Fn] = forcingRatioBox(M, pm, K, BOX)
b1 = M.beam(1);  b2 = M.beam(2);  xc = b1.xc;
ix = find(abs(M.x - xc(1)) <= BOX);  iy = find(abs(M.y - xc(2)) <= BOX);  iz = find(abs(M.z - xc(3)) <= BOX);
[X, Y, Z] = ndgrid(M.x(ix) - xc(1), M.y(iy) - xc(2), M.z(iz) - xc(3));  P = [X(:), Y(:), Z(:)];
w1 = readHarmonic(M.dir, M, 'w', 0);  w1 = w1(ix, iy, iz);
w2 = readHarmonic(M.dir, M, 'w', 1);  w2 = w2(ix, iy, iz);
if pm < 0, w2 = conj(w2); end
zw = zeros(size(M.z));  dz = diff(M.z);  zw(1:end-1) = zw(1:end-1) + 0.5*dz;  zw(2:end) = zw(2:end) + 0.5*dz;
dV = repmat(reshape(zw(iz), 1, 1, []), numel(ix), numel(iy));
n2 = beamEnvelope(b2, P);  if pm < 0, n2 = conj(n2); end
fd = w1(:).*w2(:).*dV(:);  fn = beamEnvelope(b1, P).*n2.*dV(:);
Fd = zeros(size(K, 2), 1);  Fn = Fd;
for m = 1:25:size(K, 2)
    j = m:min(m + 24, size(K, 2));  E = exp(-1i*P*K(:, j));
    Fd(j) = fd.'*E;  Fn(j) = fn.'*E;
end
end
