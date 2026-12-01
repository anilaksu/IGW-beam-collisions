function q = ttField(K, W, wgt, X)
%TTFIELD  complex amplitude sum_j W_j wgt_j exp(i K_j.X) at the points X (M x 3, relative to xc)
q = zeros(size(X, 1), 1);  c = (W(:).*wgt(:));
for i = 1:2000:size(X, 1)
    j = i:min(i + 1999, size(X, 1));
    q(j) = exp(1i*X(j, :)*K)*c;
end
end
