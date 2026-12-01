function psi = wedgeAzimuths(w1, w2, N, f, phi, kind, vdir)
%WEDGEAZIMUTHS  horizontal directions of the secondary beams from the wedge criterion
% wedge criterion (manuscript eq. 41): rays of the cone D(K) = omega_H in the
% plane of k1, +-k2 with positive coefficients; beam 1 upward along +x,
% beam 2 downward at horizontal angle phi
t1 = thetaOf(w1, N, f);  t2 = thetaOf(w2, N, f);
k1 = [sin(t1), 0, -cos(t1)];  k2 = [sin(t2)*cos(phi), sin(t2)*sin(phi), cos(t2)];
if strcmp(kind, 'sum'), sg = 1; wH = w1 + w2; else, sg = -1; wH = w1 - w2; end
k2 = sg*k2;  tH = thetaOf(wH, N, f);  nrm = cross(k1, k2);  nrm = nrm/norm(nrm);
kz = -vdir*cos(tH);                                  % upward beam: k_z < 0
% rays K = (sin tH cos p, sin tH sin p, kz) with nrm.K = 0
A = nrm(1)*sin(tH);  B = nrm(2)*sin(tH);  Cc = -nrm(3)*kz;  Rr = hypot(A, B);
psi = [];
if abs(Cc) > Rr, return; end
be = atan2(B, A);
for p = [be + acos(Cc/Rr), be - acos(Cc/Rr)]
    K = [sin(tH)*cos(p), sin(tH)*sin(p), kz];
    s = [k1(:) k2(:)]\K(:);
    if all(s > 0), psi(end+1) = mod(p + pi, 2*pi) - pi; end %#ok<AGROW>
end
psi = unique(round(psi*1e12)/1e12);
end
