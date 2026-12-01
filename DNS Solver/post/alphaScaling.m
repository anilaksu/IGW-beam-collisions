function d = alphaScaling(runDirs)
%ALPHASCALING  alpha^2 scaling of the sum-frequency transfer (two amplitudes of one collision)
% For each run: measured omega1 and omega2 beams, and the downward sum-frequency flux
% through 11 planes 0.3 <= z_c - z <= 1.8 normalized by alpha^2 P1 (alpha = A1).
for i = 1:numel(runDirs)
    M = readRunMeta(runDirs{i});  b1 = M.beam(1);  b2 = M.beam(2);
    [P1, s1, A1] = beamMeasure(M, fluxVector(M, 0), b1);  [P2, s2, A2] = beamMeasure(M, fluxVector(M, 1), b2);
    zs = linspace(0.3, 1.8, 11);  Fd = fluxProfile(M, 2, zs);
    d(i).run = M.name;  d(i).P1 = P1;  d(i).P2 = P2;  d(i).A1 = A1;  d(i).A2 = A2;  %#ok<AGROW>
    d(i).sigma = 0.5*(s1 + s2);  d(i).eps = A1;  d(i).zs = zs;  d(i).Fn_dns = Fd/(A1^2*P1);  d(i).Fdn_dns = mean(Fd(2:6));
end
end
