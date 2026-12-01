function D = nodalDiffMatrix(z)
%NODALDIFFMATRIX  differentiation matrix of the polynomial interpolant on the nodes z
% Barycentric form with the weights computed in logarithms (no overflow for the
% Legendre-Gauss-Lobatto grids of the simulations).
z = z(:);  n = numel(z);  lw = zeros(n, 1);  sg = ones(n, 1);
for j = 1:n
    d = z(j) - z([1:j-1, j+1:n]);  lw(j) = -sum(log(abs(d)));  sg(j) = prod(sign(d));
end
w = sg.*exp(lw - max(lw));
dz = bsxfun(@minus, z, z.');  dz(1:n+1:end) = 1;
D = bsxfun(@rdivide, w.', w)./dz;  D(1:n+1:end) = 0;  D(1:n+1:end) = -sum(D, 2);
end
