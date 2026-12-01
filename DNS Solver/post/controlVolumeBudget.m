function B = controlVolumeBudget(runDir, h, hz, kind, iharm)
%CONTROLVOLUMEBUDGET  energy budget of a simulated secondary harmonic in a control volume
% Steady time-averaged energy balance (Eqs. CVBudget and CVTerms of the manuscript) of the
% harmonic q = Re{Q exp(-i omega t)} at the sum (kind = 'sum', harmonic 2) or difference
% (kind = 'dif', harmonic 3) frequency (or the harmonic iharm, 0-based), integrated over the control volume
% |x - xc|, |y - yc| <= h, |z - zc| <= hz around the collision point:
%   P_NL = F_dV + Phi   (steady state),   imbalance eps_V = P_NL - F_dV - Phi  (B.residual, / P_NL)
%   P_NL = -1/2 Re int (U*.N_u + B* N_b/N^2) dV   (nonlinear power input, field B.T)
%   F_dV =  oint 1/2 Re(P U*).n dS                (energy flux through the surface, B.flux)
%   Phi  =  1/2 int (nu |grad U|^2 + kappa/N^2 |grad B|^2) dV   (dissipation, B.Phi)
% with N_u, N_b the amplitudes of (u.grad)u and u.grad b at the frequency, built from
% the mother-wave harmonics 0 (omega1) and 1 (omega2): for the sum frequency
% 1/2[(U1.grad)Q2 + (U2.grad)Q1], for the difference 1/2[(U1.grad)Q2* + (U2*.grad)Q1].
% The power input to the mother waves, P_NL1 + P_NL2 (B.T1 + B.T2), is returned for the triad check.
% x, y derivatives are spectral, z derivatives use the differentiation matrix of the
% Legendre-Gauss-Lobatto nodes, integrals the trapezoidal rule in x, y (faces with
% weight 1/2) and the nodal quadrature in z.  Where only w and p of the secondary harmonic are
% stored (harmonic_reduced = 1) and b of no harmonic, the missing fields are reconstructed from
% the inviscid equations at each frequency, including the nonlinear forcing (B.reconstructed).  Units: N, rho0 = 1 (kinematic pressure).
if nargin < 2, h = 1.5; end
if nargin < 3, hz = 1.0; end
if nargin < 4, kind = 'sum'; end
if nargin < 5 || isempty(iharm), iharm = 2 + strcmp(kind, 'dif'); end   % 0-based index of the secondary harmonic
M = readRunMeta(runDir);  xc = M.beam(1).xc;  N2 = M.N^2;
is = iharm + 1;                                    % MATLAB index of the secondary harmonic
ix = find(abs(M.x - xc(1)) <= h + 1e-12);  iy = find(abs(M.y - xc(2)) <= h + 1e-12);
iz = find(abs(M.z - xc(3)) <= hz + 1e-12);
dx = M.Lx/M.Nx;  dy = M.Ly/M.Ny;
wx = dx*ones(numel(ix), 1);  wx([1 end]) = dx/2;  wy = dy*ones(numel(iy), 1);  wy([1 end]) = dy/2;
wz = nodalQuadWeights(M.z, M.z(iz(end)), M.z(iz(1)));  wz = wz(iz);
W3 = bsxfun(@times, wx*wy.', reshape(wz, 1, 1, []));
kx = 2*pi/M.Lx*[0:ceil(M.Nx/2) - 1, -floor(M.Nx/2):-1].';
ky = 2*pi/M.Ly*[0:ceil(M.Ny/2) - 1, -floor(M.Ny/2):-1];
Dz = nodalDiffMatrix(M.z);
sub = @(a) a(ix, iy, iz);
H = cell(1, 3);  vars = 'uvwpb';
has = @(v, m) exist(fullfile(runDir, sprintf('harm_%s_%d.c128', v, m)), 'file') == 2;
B.reconstructed = '';
for m = [1 2 is]
    for v = vars
        if has(v, m - 1), H{min(m, 3)}.(v) = readHarmonic(runDir, M, v, m - 1); else, H{min(m, 3)}.(v) = []; end
    end
end
for m = 1:2                                        % mother waves: b from w (linear, inviscid)
    if isempty(H{m}.b), H{m}.b = N2*H{m}.w/(1i*M.omegas(m));  B.reconstructed = [B.reconstructed 'b mothers; ']; end
end
cjm = @(S) structfun(@conj, S, 'UniformOutput', false);
if strcmp(kind, 'sum')
    pairs = {H{1}, H{2}};  m1 = {H{3}, cjm(H{2})};  m2 = {H{3}, cjm(H{1})};
else
    pairs = {H{1}, cjm(H{2})};  m1 = {H{3}, H{2}};  m2 = {H{1}, cjm(H{3})};
end
if isempty(H{3}.u) || isempty(H{3}.v) || isempty(H{3}.b)
    % harmonic_reduced = 1 (only w and p of the secondary harmonic stored): u, v and b from the
    % inviscid momentum and buoyancy equations at the frequency, with the nonlinear forcing
    %   -i om U - f V + N_u = -P_x,  -i om V + f U + N_v = -P_y,  -i om B + N_b + N^2 W = 0
    Nf = forcingFull(pairs);  om = M.omegas(is);
    if isempty(H{3}.u) || isempty(H{3}.v)
        Ph = fft(fft(H{3}.p, [], 1), [], 2);
        Px = ifft(ifft(bsxfun(@times, 1i*kx, Ph), [], 1), [], 2) + Nf.u;
        Py = ifft(ifft(bsxfun(@times, 1i*ky, Ph), [], 1), [], 2) + Nf.v;
        d = M.f^2 - om^2;  H{3}.u = (1i*om*Px - M.f*Py)/d;  H{3}.v = (1i*om*Py + M.f*Px)/d;
        clear Ph Px Py;  B.reconstructed = [B.reconstructed 'u, v secondary; '];
    end
    if isempty(H{3}.b), H{3}.b = (N2*H{3}.w + Nf.b)/(1i*om);  B.reconstructed = [B.reconstructed 'b secondary; ']; end
    clear Nf
    if strcmp(kind, 'sum'), m1 = {H{3}, cjm(H{2})};  m2 = {H{3}, cjm(H{1})}; else, m1 = {H{3}, H{2}};  m2 = {H{1}, cjm(H{3})}; end
end
S = H{3};
B.box = [M.x(ix([1 end])).', M.y(iy([1 end])).', M.z(iz([end 1])).'];
B.T = transfer(S, pairs);
B.T1 = transfer(H{1}, m1);  B.T2 = transfer(H{2}, m2);
B.Phi = dissipation(S);  B.Phi1 = dissipation(H{1});  B.Phi2 = dissipation(H{2});
[B.flux, B.faces] = outflux(S);
B.residual = (B.T - B.flux - B.Phi)/B.T;
B.triad = (B.T1 + B.T2 + B.T)/B.T;
P1 = beamFluxNominal(M.beam(1), M.N);  B.TnormP1 = B.T/P1;

    function [gx, gy, gz] = grad(a)
        gx = sub(ifft(bsxfun(@times, 1i*kx, fft(a, [], 1)), [], 1));
        gy = sub(ifft(bsxfun(@times, 1i*ky, fft(a, [], 2)), [], 2));
        sz = size(a);  gz = reshape(Dz*reshape(permute(a, [3 1 2]), sz(3), []), [sz(3) sz(1) sz(2)]);
        gz = sub(permute(gz, [2 3 1]));
    end
    function Nq = forcingFull(pr)
        % nonlinear terms (A.grad)C + (C.grad)A, halved, of u, v and b on the whole grid
        A = pr{1};  C = pr{2};  Nq = struct('u', 0, 'v', 0, 'b', 0);
        for o = 1:2
            if o == 2, tmp = A;  A = C;  C = tmp; end
            for v = 'uvb'
                a = C.(v);  sz = size(a);
                gx = ifft(bsxfun(@times, 1i*kx, fft(a, [], 1)), [], 1);
                gy = ifft(bsxfun(@times, 1i*ky, fft(a, [], 2)), [], 2);
                gz = permute(reshape(Dz*reshape(permute(a, [3 1 2]), sz(3), []), [sz(3) sz(1) sz(2)]), [2 3 1]);
                Nq.(v) = Nq.(v) + 0.5*(A.u.*gx + A.v.*gy + A.w.*gz);
            end
        end
    end
    function T = transfer(Q, pr)
        A = pr{1};  C = pr{2};  Nq = struct('u', 0, 'v', 0, 'w', 0, 'b', 0);
        for o = 1:2
            if o == 2, tmp = A;  A = C;  C = tmp; end       % (A.grad)C + (C.grad)A
            for v = 'uvwb'
                [gx, gy, gz] = grad(C.(v));
                Nq.(v) = Nq.(v) + 0.5*(sub(A.u).*gx + sub(A.v).*gy + sub(A.w).*gz);
            end
        end
        dens = conj(sub(Q.u)).*Nq.u + conj(sub(Q.v)).*Nq.v + conj(sub(Q.w)).*Nq.w + conj(sub(Q.b)).*Nq.b/N2;
        T = -0.5*real(sum(dens(:).*W3(:)));
    end
    function Phi = dissipation(Q)
        Phi = 0;
        for v = 'uvwb'
            c = M.nu;  if v == 'b', c = M.kappa/N2; end
            [gx, gy, gz] = grad(Q.(v));
            g2 = abs(gx).^2 + abs(gy).^2 + abs(gz).^2;
            Phi = Phi + 0.5*c*sum(g2(:).*W3(:));
        end
    end
    function [F, fc] = outflux(Q)
        Pq = sub(Q.p);  fx = 0.5*real(Pq.*conj(sub(Q.u)));  fy = 0.5*real(Pq.*conj(sub(Q.v)));
        fz = 0.5*real(Pq.*conj(sub(Q.w)));
        Ayz = wy*wz.';  Axz = wx*wz.';  Axy = wx*wy.';
        fc.xm = -sum(sum(squeeze(fx(1, :, :)).*Ayz));  fc.xp = sum(sum(squeeze(fx(end, :, :)).*Ayz));
        fc.ym = -sum(sum(squeeze(fy(:, 1, :)).*Axz));  fc.yp = sum(sum(squeeze(fy(:, end, :)).*Axz));
        fc.zp = sum(sum(fz(:, :, 1).*Axy));  fc.zm = -sum(sum(fz(:, :, end).*Axy));   % z index 1 = top
        F = fc.xm + fc.xp + fc.ym + fc.yp + fc.zp + fc.zm;
    end
end

function P = beamFluxNominal(b, N)
% energy flux of a Gaussian tube beam with the nominal amplitude and width (f = 0)
k = b.k;  om = b.omega;  K2 = sum(k.^2);
pr = (om^2 - N^2)/(om*k(3));  u = pr*k(1)/om;  v = pr*k(2)/om;
E = 0.25*(abs(u)^2 + abs(v)^2 + 1) + 0.25*N^2/om^2;
cg = [k(1)*(N^2 - om^2), k(2)*(N^2 - om^2), -k(3)*om^2]/(om*K2);
P = E*norm(cg)*pi*b.sigma^2*b.amp^2;
end
