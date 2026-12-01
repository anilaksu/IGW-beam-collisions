function B = controlVolumeTotal(runDir, h, hz, forcingDir)
%CONTROLVOLUMETOTAL  steady energy balance of the whole time-harmonic field in a control volume
% Steady time-averaged energy balance (Eqs. CVBudget, CVTerms and CVTotal of the manuscript)
% of every stored harmonic q_n = Re{Q_n exp(-i omega_n t)} of a collision simulation, i.e.
% the two mother waves (omega_1, omega_2) and the secondary waves (omega_1 + omega_2 and,
% where stored, omega_1 - omega_2), in the control volume |x - xc|, |y - yc| <= h,
% |z - zc| <= hz around the collision point, or, for h = [x0 x1 y0 y1 z0 z1], in the box
% x0 <= x - xc <= x1, y0 <= y - yc <= y1, z0 <= z - zc <= z1 (cvBox.m: box that keeps the
% forcing regions of the wave makers outside):
%   P_H,n + P_NL,n = F_dV,n + Phi_n + eps_n,   summed over n: sum P_H = sum (F_dV + Phi) - sum P_NL,
%   P_H,n  =  1/2 Re int (U_n*.H_n + B_n* H_b,n/N^2) dV   (power of the wave maker of beam n inside V;
%             zero for the secondary harmonics; from the forcing written by igwdns, dump_forcing = 1,
%             in forcingDir, forcing_<beam>_<u|v|w|b>.c128)
%   P_NL,n = -1/2 Re int (U_n*.N_u,n + B_n* N_b,n/N^2) dV   (nonlinear power input)
%   F_dV,n =  oint 1/2 Re(P_n U_n*).n dS = F_out,n - F_in,n  (outgoing and incoming parts)
%   Phi_n  =  1/2 int (nu |grad U_n|^2 + kappa/N^2 |grad B_n|^2) dV
% N_u,n and N_b,n are the components at omega_n of (u.grad)u and u.grad b built from all
% pairs of stored harmonics whose frequencies add or subtract to omega_n:
%   omega_s: (1, 2);  omega_d: (1, 2*);  omega_1: (s, 2*), (d, 2);  omega_2: (s, 1*), (1, d*).
% The harmonics 2 omega_i and the mean flow are not stored; their exchanges with the stored
% harmonics, of the same order as those with the secondary waves, enter the imbalances eps_n.
% Units: N, rho0 = 1; returned values normalized by the nominal flux P_omega1 of the omega_1 beam.
% Compatible with MATLAB R2015a and Octave.
if nargin < 2, h = 2.0; end
if nargin < 3, hz = 4/3; end
if nargin < 4, forcingDir = ''; end
M = readRunMeta(runDir);  xc = M.beam(1).xc;  N2 = M.N^2;  om = M.omegas(:).';
if numel(h) == 1, h = [-h h -h h -hz hz]; end
ix = find(M.x - xc(1) >= h(1) - 1e-12 & M.x - xc(1) <= h(2) + 1e-12);
iy = find(M.y - xc(2) >= h(3) - 1e-12 & M.y - xc(2) <= h(4) + 1e-12);
iz = find(M.z - xc(3) >= h(5) - 1e-12 & M.z - xc(3) <= h(6) + 1e-12);
dx = M.Lx/M.Nx;  dy = M.Ly/M.Ny;
wx = dx*ones(numel(ix), 1);  wx([1 end]) = dx/2;  wy = dy*ones(numel(iy), 1);  wy([1 end]) = dy/2;
wz = nodalQuadWeights(M.z, M.z(iz(end)), M.z(iz(1)));  wz = wz(iz);
W3 = bsxfun(@times, wx*wy.', reshape(wz, 1, 1, []));
kx = 2*pi/M.Lx*[0:ceil(M.Nx/2) - 1, -floor(M.Nx/2):-1].';
ky = 2*pi/M.Ly*[0:ceil(M.Ny/2) - 1, -floor(M.Ny/2):-1];
Dz = nodalDiffMatrix(M.z);
sub = @(a) a(ix, iy, iz);
% identify the stored harmonics: 1 = omega_1, 2 = omega_2, s = sum, d = difference
nh = numel(om);  id.s = find(abs(om - (om(1) + om(2))) < 1e-6);  id.d = find(abs(om - abs(om(1) - om(2))) < 1e-6);
H = cell(1, nh);
for n = 1:nh
    for v = 'uvwpb', H{n}.(v) = sub3(readHarmonic(runDir, M, v, n - 1)); end
end
% gradients restricted to V, computed once per harmonic and variable
G = cell(1, nh);
for n = 1:nh
    for v = 'uvwb', [G{n}.(v).x, G{n}.(v).y, G{n}.(v).z] = grad(H{n}.(v).full); end
    for v = 'uvwpb', H{n}.(v).full = []; end      % keep only the values in V
end
% pairs (a, c, conj c) whose frequencies combine to omega_n
pr = cell(1, nh);
pr{1} = zeros(0, 3);  pr{2} = zeros(0, 3);
if ~isempty(id.s), pr{id.s} = [1 2 0];  pr{1} = [pr{1}; id.s 2 1];  pr{2} = [pr{2}; id.s 1 1]; end
if ~isempty(id.d), pr{id.d} = [1 2 1];  pr{1} = [pr{1}; id.d 2 0];  pr{2} = [pr{2}; 1 id.d 1]; end
P1 = beamFluxNominal(M.beam(1), M.N);
B.omega = om;  B.id = id;  B.box = [M.x(ix([1 end])).', M.y(iy([1 end])).', M.z(iz([end 1])).'];
for n = 1:nh
    Q = H{n};
    B.PNL(n) = transfer(Q, pr{n})/P1;
    [Fo, Fi] = outflux(Q);  B.Fout(n) = Fo/P1;  B.Fin(n) = Fi/P1;  B.F(n) = (Fo - Fi)/P1;
    B.Phi(n) = dissipation(G{n})/P1;
    B.PH(n) = 0;
    if n <= 2 && ~isempty(forcingDir)              % wave maker of beam n acts at omega_n
        Hf = struct();
        for v = 'uvwb', Hf.(v) = sub(readForcing(forcingDir, M, n - 1, v)); end
        d = conj(Q.u.v).*Hf.u + conj(Q.v.v).*Hf.v + conj(Q.w.v).*Hf.w + conj(Q.b.v).*Hf.b/N2;
        B.PH(n) = 0.5*real(sum(d(:).*W3(:)))/P1;
    end
    B.eps(n) = B.PH(n) + B.PNL(n) - B.F(n) - B.Phi(n);
end
B.PHsum = sum(B.PH);
B.PNLsum = sum(B.PNL);  B.Fnet = sum(B.F);  B.PhiTot = sum(B.Phi);  B.epsTot = sum(B.eps);
B.FinTot = sum(B.Fin);  B.FoutTot = sum(B.Fout);

    function S = sub3(a)
        S.full = a;  S.v = sub(a);
    end
    function [gx, gy, gz] = grad(a)
        gx = sub(ifft(bsxfun(@times, 1i*kx, fft(a, [], 1)), [], 1));
        gy = sub(ifft(bsxfun(@times, 1i*ky, fft(a, [], 2)), [], 2));
        sz = size(a);  gz = reshape(Dz*reshape(permute(a, [3 1 2]), sz(3), []), [sz(3) sz(1) sz(2)]);
        gz = sub(permute(gz, [2 3 1]));
    end
    function T = transfer(Q, p)
        Nq = struct('u', 0, 'v', 0, 'w', 0, 'b', 0);
        for r = 1:size(p, 1)
            a = p(r, 1);  c = p(r, 2);  cj = p(r, 3);
            for o = 1:2                                    % (A.grad)C + (C.grad)A
                if o == 1, ia = a; ic = c; ca = 0; cc = cj; else, ia = c; ic = a; ca = cj; cc = 0; end
                ua = cf(H{ia}.u.v, ca);  va = cf(H{ia}.v.v, ca);  wa = cf(H{ia}.w.v, ca);
                for v = 'uvwb'
                    g = G{ic}.(v);
                    Nq.(v) = Nq.(v) + 0.5*(ua.*cf(g.x, cc) + va.*cf(g.y, cc) + wa.*cf(g.z, cc));
                end
            end
        end
        dens = conj(Q.u.v).*Nq.u + conj(Q.v.v).*Nq.v + conj(Q.w.v).*Nq.w + conj(Q.b.v).*Nq.b/N2;
        T = -0.5*real(sum(dens(:).*W3(:)));
    end
    function y = cf(x, c)
        if c, y = conj(x); else, y = x; end
    end
    function Phi = dissipation(g)
        Phi = 0;
        for v = 'uvwb'
            c = M.nu;  if v == 'b', c = M.kappa/N2; end
            g2 = abs(g.(v).x).^2 + abs(g.(v).y).^2 + abs(g.(v).z).^2;
            Phi = Phi + 0.5*c*sum(g2(:).*W3(:));
        end
    end
    function [Fo, Fi] = outflux(Q)
        Pq = Q.p.v;  fx = 0.5*real(Pq.*conj(Q.u.v));  fy = 0.5*real(Pq.*conj(Q.v.v));  fz = 0.5*real(Pq.*conj(Q.w.v));
        Ayz = wy*wz.';  Axz = wx*wz.';  Axy = wx*wy.';
        q = {-squeeze(fx(1, :, :)), Ayz; squeeze(fx(end, :, :)), Ayz; -squeeze(fy(:, 1, :)), Axz; ...
             squeeze(fy(:, end, :)), Axz; fz(:, :, 1), Axy; -fz(:, :, end), Axy};   % outward normal flux densities
        Fo = 0;  Fi = 0;
        for k = 1:6
            f = q{k, 1}.*q{k, 2};  Fo = Fo + sum(f(f > 0));  Fi = Fi - sum(f(f < 0));
        end
    end
end

function C = readForcing(dirn, M, ib, v)
% complex forcing C_q of beam ib (0-based) written by igwdns with dump_forcing = 1
fid = fopen(fullfile(dirn, sprintf('forcing_%d_%s.c128', ib, v)), 'r');
if fid < 0, error('readForcing: no forcing_%d_%s.c128 in %s', ib, v, dirn); end
a = fread(fid, inf, 'double');  fclose(fid);
C = reshape(complex(a(1:2:end), a(2:2:end)), M.Nx, M.Ny, M.Nz + 1);
end

function P = beamFluxNominal(b, N)
% energy flux of a Gaussian tube beam with the nominal amplitude and width (f = 0)
k = b.k;  om = b.omega;  K2 = sum(k.^2);
pr = (om^2 - N^2)/(om*k(3));  u = pr*k(1)/om;  v = pr*k(2)/om;
E = 0.25*(abs(u)^2 + abs(v)^2 + 1) + 0.25*N^2/om^2;
cg = [k(1)*(N^2 - om^2), k(2)*(N^2 - om^2), -k(3)*om^2]/(om*K2);
P = E*norm(cg)*pi*b.sigma^2*b.amp^2;
end
