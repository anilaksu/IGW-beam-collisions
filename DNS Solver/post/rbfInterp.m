function out = rbfInterp(M, fields, T, nb, patch)
%RBFINTERP  local multiquadric radial basis function interpolation of simulated fields
% Three-dimensional form of the interpolation of Aksu (2016, MSc thesis, Cornell
% University, section 3.2): near the target points, a field q is represented by
%   q(x) = sum_j alpha_j f(x; x_j),   f(x; x_j) = (|x - x_j|^2 + c^2)^(1/2),
% over the nb grid points nearest to the centre of a small patch of targets (plus all
% grid points within the patch radius), with c = 2 r_min (r_min: smallest distance
% between these grid points).  One factorization serves all fields.
% fields: cell array of arrays F(ix, iy, iz); T: targets (M x 3).  Returns out{i} (M x 1).
if nargin < 4, nb = 200; end
if nargin < 5, patch = 0.25; end
nf = numel(fields);  out = cell(1, nf);
for i = 1:nf, out{i} = nan(size(T, 1), 1); end
[~, ~, g] = unique(floor(T/patch), 'rows');
dxy = [M.Lx/M.Nx, M.Ly/M.Ny];
for p = 1:max(g)
    it = find(g == p);  Tp = T(it, :);  ctr = mean(Tp, 1);
    rad = sqrt(max(sum(bsxfun(@minus, Tp, ctr).^2, 2)));
    rc = max([rad, 2*max(dxy)]);
    while true
        ix = find(abs(M.x - ctr(1)) <= rc);  iy = find(abs(M.y - ctr(2)) <= rc);  iz = find(abs(M.z - ctr(3)) <= rc);
        if numel(ix)*numel(iy)*numel(iz) >= 2*nb, break; end
        rc = 1.3*rc;
    end
    [IX, IY, IZ] = ndgrid(ix, iy, iz);
    Pc = [M.x(IX(:)), M.y(IY(:)), M.z(IZ(:))];
    d2 = sum(bsxfun(@minus, Pc, ctr).^2, 2);
    [d2s, o] = sort(d2);
    sel = unique([o(1:nb); o(d2s <= (rad + 1e-12)^2)]);
    lin = sub2ind([M.Nx, M.Ny, M.Nz + 1], IX(sel), IY(sel), IZ(sel));
    P = Pc(sel, :);
    D2 = bsxfun(@plus, sum(P.^2, 2), sum(P.^2, 2).') - 2*(P*P.');  D2 = max(D2, 0);
    D2(1:size(P, 1) + 1:end) = 0;
    rmin = sqrt(min(D2(D2 > 1e-24)));  c2 = (2*rmin)^2;
    A = sqrt(D2 + c2);  [L, U, Pm] = lu(A);
    T2 = bsxfun(@plus, sum(Tp.^2, 2), sum(P.^2, 2).') - 2*(Tp*P.');  E = sqrt(max(T2, 0) + c2);
    for i = 1:nf
        alpha = U\(L\(Pm*fields{i}(lin)));
        out{i}(it) = E*alpha;
    end
end
end
