function tubeSurface(xi, sig, Lb, col)
%TUBESURFACE  translucent tube of radius sigma along the axis xi
e1 = cross(xi, [0 0 1]);  e1 = e1/norm(e1);  e2 = cross(xi, e1);
[U, PH] = meshgrid(linspace(-Lb, Lb, 2), linspace(0, 2*pi, 48));
X = U*xi(1) + sig*(cos(PH)*e1(1) + sin(PH)*e2(1));
Y = U*xi(2) + sig*(cos(PH)*e1(2) + sin(PH)*e2(2));
Z = U*xi(3) + sig*(cos(PH)*e1(3) + sin(PH)*e2(3));
surf(X, Y, Z, 'FaceColor', col, 'EdgeColor', 'none', 'FaceAlpha', 0.12);
plot3(X(:, 1), Y(:, 1), Z(:, 1), 'Color', col, 'LineWidth', 0.6);
plot3(X(:, 2), Y(:, 2), Z(:, 2), 'Color', col, 'LineWidth', 0.6);
plot3([-Lb Lb]*xi(1), [-Lb Lb]*xi(2), [-Lb Lb]*xi(3), '--', 'Color', col, 'LineWidth', 0.8);
end
