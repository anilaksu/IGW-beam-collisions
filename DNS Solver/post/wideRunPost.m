function wideRunPost(runName)
%WIDERUNPOST  extract the data of one wide-beam simulation (casesWide.m) and keep them
% Saves post/wide/<run>.mat with everything the analysis of section V needs, so that the
% large harmonic files can be deleted afterwards (run_wide_queue.sh):
%   mother waves: power, width and amplitude at the collision (beamMeasure, rotation);
%   sum-frequency families A, B, C: W, P of the secondary harmonic on the horizontal planes
%     z = z_c -+ zs (zs = 0.3:0.15:3.2) on the radiating and on the opposite side, and their fluxes;
%   difference families U, D: radial flux through the vertical cylinders r = 1.5:0.25:4.5 about
%     x_c (azimuthal profile and total) and W on the cylinders r = 2.5, 3, 3.5;
%   control-volume energy budget of the secondary harmonic (|x-xc|,|y-yc| <= 2, |z-zc| <= 4/3);
%   single beams: w and p of the mother wave are kept in the run folder instead.
% Compatible with MATLAB R2015a and Octave.
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
rd = fullfile(here, '..', 'runs', runName);  M = readRunMeta(rd);
R.run = runName;  R.M = rmfield(M, {'input'});  R.input = M.input;  xc = M.beam(1).xc;
fam = runName(5);
if fam == 'S', R.single = true;  save(fullfile(here, 'wide', [runName '.mat']), 'R');  return; end
f = M.f;  sg = M.beam(1).sigma;
for i = 1:2
    b = M.beam(i);  [P, s] = beamMeasure(M, fluxVector(M, i - 1), b, -0.8*sg, 0.4, 3.3*sg);
    R.P(i) = P;  R.sigma(i) = s;  R.A(i) = sqrt(P/ttTubePower(b.k, 1, s, f));
end
if any(fam == 'ABC'), is = 2; else, is = 3; end
R.omega = M.omegas(is + 1);
W = readHarmonic(rd, M, 'w', is);  Ph = readHarmonic(rd, M, 'p', is);
if any(fam == 'ABC')
    R.kind = 'sum';  R.zs = 0.3:0.15:3.2;  nz = numel(R.zs);
    R.Wdn = zeros(M.Nx, M.Ny, nz);  R.Pdn = R.Wdn;  R.Wup = R.Wdn;  R.Pup = R.Wdn;  R.Fdn = zeros(1, nz);  R.Fup = R.Fdn;
    for j = 1:nz
        zd = xc(3) - R.zs(j);  zu = xc(3) + R.zs(j);
        R.Wdn(:, :, j) = interpZ(M, W, zd);  R.Pdn(:, :, j) = interpZ(M, Ph, zd);
        R.Wup(:, :, j) = interpZ(M, W, zu);  R.Pup(:, :, j) = interpZ(M, Ph, zu);
        q = 0.5*real(R.Pdn(:, :, j).*conj(R.Wdn(:, :, j)));  R.Fdn(j) = -sum(q(:))*M.dA;
        q = 0.5*real(R.Pup(:, :, j).*conj(R.Wup(:, :, j)));  R.Fup(j) = sum(q(:))*M.dA;
    end
else
    R.kind = 'dif';  R.rs = 1.5:0.25:4.5;  nr = numel(R.rs);
    I = {readHarmonic(rd, M, 'u', is), readHarmonic(rd, M, 'v', is), Ph};
    R.F = zeros(1, nr);  R.Fth = zeros(144, nr);  R.Fup = R.F;  R.Fdn = R.F;
    for j = 1:nr
        [fl, ~, ZZ] = cylinderFlux(M, I, xc, R.rs(j), is);
        R.F(j) = sum(fl(:));  R.Fth(:, j) = sum(fl, 2);
        R.Fup(j) = sum(fl(ZZ > xc(3)));  R.Fdn(j) = sum(fl(ZZ <= xc(3)));
    end
    zz = (min(M.z) + M.input.sponge_z):0.03:(max(M.z) - M.input.sponge_z + 1e-9);  thc = 2*pi*(0:143)/144;
    [TH, ZZ] = ndgrid(thc, zz);  R.cylZ = zz;  R.cylR = [2.5 3 3.5];
    for j = 1:3
        Pt = [xc(1) + R.cylR(j)*cos(TH(:)), xc(2) + R.cylR(j)*sin(TH(:)), ZZ(:)];
        o = rbfInterp(M, {W}, Pt);  R.Wcyl{j} = reshape(o{1}, size(TH));
    end
end
clear W Ph I
B = controlVolumeBudget(rd, 2.0, 4/3, R.kind, is);
R.cv = rmfield(B, 'faces');
save(fullfile(here, 'wide', [runName '.mat']), 'R');
end
