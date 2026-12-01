function w = synthesizeSection(S, x0, ys, zs, zb)
%SYNTHESIZESECTION  radiated vertical velocity in a vertical plane
% radiated w in the plane x = x0: upward beam above, downward beam below
% the collision box (zero inside the forced region)
w = zeros(numel(ys), numel(zs));  nn = S.nx*S.ny;
for dirn = 1:2
    if dirn == 1, Wh = S.Wup; kz = -S.a; else, Wh = S.Wdn; kz = S.a; end
    keep = abs(Wh(:)) > 1e-4*max(abs(Wh(:)) + realmin);
    kxv = S.KX(keep);  kyv = S.KY(keep);  kzv = kz(keep);
    amp = Wh(keep).*exp(1i*kxv*(x0 - S.x1))/nn;
    E = exp(1i*(ys(:) - S.y1)*kyv.');
    for j = 1:numel(zs)
        if (dirn == 1 && zs(j) > max(zb)) || (dirn == 2 && zs(j) < min(zb))
            w(:, j) = E*(amp.*exp(1i*kzv*zs(j)));
        end
    end
end
end
