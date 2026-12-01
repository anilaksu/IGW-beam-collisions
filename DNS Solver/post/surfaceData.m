function d = surfaceData(runDir, key)
%SURFACEDATA  flux and direction of a downward sum-frequency beam on each measurement plane
% Planes z_c - z = 0.3, 0.6, ..., 1.8 (configuration A, phi <= 90 deg) or 1.5, 1.8, 2.1
% (key 'B', or configuration A with phi >= 120 deg); flux normalized by alpha^2 P1 of the
% measured omega1 beam; |direction| from the omega1 beam; detection limit above.
M = readRunMeta(runDir);  b1 = M.beam(1);  xc = b1.xc;
[P1, ~, A1] = beamMeasure(M, fluxVector(M, 0), b1);  nrm = A1^2*P1;
phi = round(atan2(M.beam(2).k(2), M.beam(2).k(1))*180/pi);
if strcmp(key, 'A') && phi <= 90, zs = [0.3 0.6 0.9 1.2 1.5 1.8]; else, zs = [1.5 1.8 2.1]; end
F = zeros(size(zs));  psi = F;  psi1 = atan2(b1.k(2), b1.k(1))*180/pi;
for i = 1:numel(zs)
    q = planeFlux(M, 2, xc(3) - zs(i));  F(i) = -sum(q(:))*M.dA/nrm;
    m = fluxDirection(M, 2, xc(3) - zs(i));  psi(i) = abs(angle(exp(1i*(m - psi1)*pi/180))*180/pi);
end
up = zeros(1, 3);  zu = [1.5 1.8 2.1];
for i = 1:3, q = planeFlux(M, 2, xc(3) + zu(i));  up(i) = sum(q(:))*M.dA/nrm; end
d.run = M.name;  d.phi = phi;  d.z = zs;  d.Fn = F;  d.psi = psi;  d.detection = max(abs(up));
end
