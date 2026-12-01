function a0 = interpZ(M, A, z0)
%INTERPZ  value of a field A(ix, iy, iz) on the horizontal plane z = z0
% Barycentric interpolation in z with the weights (-1)^j (halved at the ends) of the
% Lobatto points, as used throughout the post-processing of the simulations.
n = M.Nz;  zc = (M.z(1) + M.z(end))/2;
xj = 2*(M.z - zc)/M.Lz;  x0 = 2*(z0 - zc)/M.Lz;
wj = (-1).^(0:n).';  wj([1 end]) = wj([1 end])/2;
d = x0 - xj;
[dm, j] = min(abs(d));
if dm < 1e-14, a0 = A(:, :, j); return; end
c = wj./d;
a0 = reshape(reshape(A, [], n + 1)*c, size(A, 1), size(A, 2))/sum(c);
end
