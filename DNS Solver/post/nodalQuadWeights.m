function wq = nodalQuadWeights(z, a, b)
%NODALQUADWEIGHTS  weights of the integral over [a, b] of the polynomial interpolant on z
% Legendre moments of the nodal interpolant on the interval spanned by the nodes.
z = z(:);  n = numel(z);  zc = (max(z) + min(z))/2;  h = (max(z) - min(z))/2;
t = (z - zc)/h;  ta = (a - zc)/h;  tb = (b - zc)/h;
V = legendreTable(t, n);  Pa = legendreTable(ta, n + 1);  Pb = legendreTable(tb, n + 1);
mom = zeros(n, 1);  mom(1) = tb - ta;
for k = 1:n - 1        % int P_k = (P_{k+1} - P_{k-1})/(2k + 1)
    mom(k + 1) = ((Pb(k + 2) - Pb(k)) - (Pa(k + 2) - Pa(k)))/(2*k + 1);
end
wq = (V.'\mom)*h;
end

function P = legendreTable(t, n)
% P(i, k + 1) = P_k(t(i)), k = 0..n-1
P = zeros(numel(t), n);  P(:, 1) = 1;  if n > 1, P(:, 2) = t(:); end
for k = 1:n - 2
    P(:, k + 2) = ((2*k + 1)*t(:).*P(:, k + 1) - k*P(:, k))/(k + 1);
end
end
