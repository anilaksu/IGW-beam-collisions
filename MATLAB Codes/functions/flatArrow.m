function flatArrow(ax, x, y, col)
%FLATARROW  2-D arrow from (x(1), y(1)) to (x(2), y(2)) with a small filled head
d = [x(2) - x(1), y(2) - y(1)];  L = hypot(d(1), d(2));  u = d/L;  v = [-u(2), u(1)];
hl = 0.3*L;  hw = 0.1*L;  b = [x(2), y(2)] - hl*u;
plot(ax, [x(1) b(1)], [y(1) b(2)], '-', 'Color', col, 'LineWidth', 1.4)
patch([x(2), b(1) + hw*v(1), b(1) - hw*v(1)], [y(2), b(2) + hw*v(2), b(2) - hw*v(2)], col, ...
      'EdgeColor', col, 'Parent', ax)
end
