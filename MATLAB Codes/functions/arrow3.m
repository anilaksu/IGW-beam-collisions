function arrow3(p0, d, col)
%ARROW3  3-D arrow: shaft and conical head
L = norm(d);  e = d/L;  hl = min(0.35, 0.4*L);  r = 0.11;
p1 = p0 + (L - hl)*e;
plot3([p0(1) p1(1)], [p0(2) p1(2)], [p0(3) p1(3)], '-', 'Color', col, 'LineWidth', 1.6);
a = cross(e, [0 0 1]);  if norm(a) < 1e-6, a = cross(e, [1 0 0]); end
a = a/norm(a);  b = cross(e, a);
[T, S] = meshgrid(linspace(0, 2*pi, 24), [0 1]);
X = p1(1) + S.*(r*(cos(T)*a(1) + sin(T)*b(1))) + (1 - S)*0 + (1 - S).*0;
X = p1(1) + (1 - S).*r.*(cos(T)*a(1) + sin(T)*b(1)) + S*hl*e(1);
Y = p1(2) + (1 - S).*r.*(cos(T)*a(2) + sin(T)*b(2)) + S*hl*e(2);
Z = p1(3) + (1 - S).*r.*(cos(T)*a(3) + sin(T)*b(3)) + S*hl*e(3);
surf(X, Y, Z, 'FaceColor', col, 'EdgeColor', 'none');
end
