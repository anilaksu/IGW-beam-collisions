function controlVolumeSchematic(P)
%CONTROLVOLUMESCHEMATIC  schematic of the control volume of the steady energy balance
% Control volume V of the whole field for the right-angle collision of configuration A
% (cvBox.m for wideA_phi90: x0 <= x - xc <= x1 etc., box below), which keeps the effective forcing
% regions of the two wave makers, |G_i| >= exp(-2), i.e. the ellipsoids with twice the widths
% sigma_xi, sigma_zeta, sigma_z of Eq. FocusedRegion (shaded), outside; omega_1/N = 0.5 beam
% (upward), omega_2/N = 0.3 beam (downward), forcing regions centred d = 3 sigma upstream of the
% collision point, and the downward sum-frequency beam leaving V through its lower face.
% Lengths in lambda_x, sigma = lambda_x.  Compatible with MATLAB R2015a and Octave.
C = dnsColours();  cv = [0.45 0.20 0.55];  gr = [0.35 0.35 0.35];
bx = [-0.5 2.2 -0.8 2.2 -0.4 2.0];  d = 3;  rb = 0.38;         % box of V (cvBox), wave-maker distance, drawn tube radius
e1 = [cosd(30) 0 sind(30)];                                    % ray of omega_1 (upward, along x)
e2 = [0 cosd(asind(0.3)) -0.3];  e2 = e2/norm(e2);             % ray of omega_2 (downward, along y)
th = asind(0.8);  es = [cosd(th)*[1 1]/sqrt(2) -sind(th)];     % ray of omega_1 + omega_2 (downward)
h = newFigure(8.6, 7.4);
ax = axes('Position', [0.0 0.0 1.0 1.0]);  hold on
X = bx(1:2);  Y = bx(3:4);  Z = bx(5:6);
patch(X([1 2 2 1]), Y([1 1 2 2]), Z(1)*[1 1 1 1], [0.93 0.90 0.96], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
ellipsoid3(-d*e1, 2*[1.44 1.08 0.8], C.blue);  ellipsoid3(-d*e2, 2*[1.10 1.0 1.0], C.red);   % |G_i| >= e^-2 (x, y, z semi-axes)
tube(-d*e1, 3.4*e1, rb, C.blue, 0.35);   tube(-d*e2, 3.6*e2, rb, C.red, 0.35);
tube([0 0 0], 3.3*es, 0.8*rb, cv, 0.45);
st = {'-', 'Color', [0 0 0], 'LineWidth', 0.9};
for a = 1:2, for b = 1:2
    plot3(X, Y([a a]), Z([b b]), st{:});  plot3(X([a a]), Y, Z([b b]), st{:});  plot3(X([a a]), Y([b b]), Z, st{:});
end, end
arrow3(3.3*es, 0.7*es, cv);
arrow3(1.9*e1 + [0 0 0.75], 1.0*e1, 0.7*C.blue);  arrow3(2.1*e2 + [0 0 0.75], 1.0*e2, 0.7*C.red);
plot3(0, 0, 0, 'k.', 'MarkerSize', 12);
text(0.1, 0, 0.3, 'x_c', 'FontSize', 9);
text(-d*e1(1) - 0.6, -d*e1(2) + 0.3, 0.5, 'wave maker \omega_1', 'FontSize', 8, 'HorizontalAlignment', 'left', 'Color', 0.7*C.blue);
text(-d*e2(1), -d*e2(2), -d*e2(3) + 2.2, 'wave maker \omega_2', 'FontSize', 8, 'HorizontalAlignment', 'center', 'Color', 0.7*C.red);
text(3.5*e1(1), 3.5*e1(2), 3.5*e1(3) + 0.3, '\omega_1 beam', 'FontSize', 9, 'Color', 0.7*C.blue, 'HorizontalAlignment', 'right');
text(3.7*e2(1), 3.7*e2(2), 3.7*e2(3) - 0.7, '\omega_2 beam', 'FontSize', 9, 'Color', 0.7*C.red);
q = 3.2*es;  text(q(1) + 0.5, q(2) - 0.3, q(3) + 0.2, '\omega_1+\omega_2 beam', 'FontSize', 9, 'Color', cv, 'HorizontalAlignment', 'right');
q = 4.0*es;  text(q(1) - 0.35, q(2) + 0.2, q(3), 'F_{\partialV}', 'FontSize', 9, 'Color', cv);
text(X(1), Y(2), Z(2) + 0.3, 'V', 'FontSize', 11, 'FontAngle', 'italic');
text(X(2), Y(1) - 0.2, Z(1) - 0.35, '\partialV', 'FontSize', 10, 'FontAngle', 'italic');
o = [-2.0 3.5 -3.4];
arrow3(o, [0.9 0 0], [0 0 0]);  arrow3(o, [0 0.9 0], [0 0 0]);  arrow3(o, [0 0 0.9], [0 0 0]);
text(o(1) + 1.15, o(2), o(3), 'x', 'FontSize', 8);  text(o(1), o(2) + 1.2, o(3), 'y', 'FontSize', 8);  text(o(1), o(2), o(3) + 1.15, 'z', 'FontSize', 8);
axis equal;  axis off;  view(150, 18);  xlim([-5.6 3.9]);  ylim([-5.2 3.9]);  zlim([-3.8 3.0])
saveFigure(h, P, 'ControlVolume', 8.6, 7.4);
end

function ellipsoid3(c, ab, col)
% effective forcing region: axis-aligned ellipsoid with semi-axes ab = [ax ay az]
[U, V] = meshgrid(linspace(0, pi, 24), linspace(0, 2*pi, 36));
surf(c(1) + ab(1)*sin(U).*cos(V), c(2) + ab(2)*sin(U).*sin(V), c(3) + ab(3)*cos(U), ...
     'FaceColor', 0.55*col + 0.45, 'EdgeColor', 'none', 'FaceAlpha', 0.30);
end

function tube(p0, p1, r, col, alp)
e = (p1 - p0)/norm(p1 - p0);  a = cross(e, [0 0 1]);  a = a/norm(a);  b = cross(e, a);
[T, S] = meshgrid(linspace(0, 2*pi, 40), [0 1]);
X = p0(1) + S*(p1(1) - p0(1)) + r*(cos(T)*a(1) + sin(T)*b(1));
Y = p0(2) + S*(p1(2) - p0(2)) + r*(cos(T)*a(2) + sin(T)*b(2));
Z = p0(3) + S*(p1(3) - p0(3)) + r*(cos(T)*a(3) + sin(T)*b(3));
surf(X, Y, Z, 'FaceColor', col, 'EdgeColor', 'none', 'FaceAlpha', alp);
plot3([p0(1) p1(1)], [p0(2) p1(2)], [p0(3) p1(3)], '--', 'Color', 0.7*col, 'LineWidth', 0.6);
end

function arrow2(p, d, col)
L = norm(d);  e = d/L;  n = [-e(2) e(1)];  hl = 0.45;  hw = 0.22;
q = p + d;  b = q - hl*e;
patch([q(1) b(1) + hw*n(1) b(1) - hw*n(1)], [q(2) b(2) + hw*n(2) b(2) - hw*n(2)], col, 'EdgeColor', 'none');
plot([p(1) b(1)], [p(2) b(2)], '-', 'Color', col, 'LineWidth', 3);
end
