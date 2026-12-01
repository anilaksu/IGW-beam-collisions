function cm = divergingMap(cneg, cpos, n)
%DIVERGINGMAP  diverging colour map between two colours through white
t = linspace(-1, 1, n).';  cm = zeros(n, 3);
for i = 1:n
    if t(i) < 0, cm(i, :) = (1 + t(i))*[1 1 1] - t(i)*cneg; else, cm(i, :) = (1 - t(i))*[1 1 1] + t(i)*cpos; end
end
end
