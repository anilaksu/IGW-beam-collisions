function [ok, tab] = coplanarSelectionCheck(N, f)
%COPLANARSELECTIONCHECK  selection rules of coplanar collisions from the wedge criterion
% coplanar collisions: beam 1 incoming from quadrant I (moving left and
% down); beam 2 from quadrant q; outgoing quadrants n of the secondary beams
cases = {0.5, 0.3, 'sum', {'', '', '32', '32'};
         0.6, 0.2, 'dif', {'2', '2', '3', '3'};
         0.6, 0.3, 'dif', {'2', '', '', '3'};
         0.5, 0.3, 'dif', {'12', '', '', '43'}};
cg = {[-1 -1], [1 -1], [1 1], [-1 1]};  ok = true;  tab = cell(size(cases, 1), 1);
for c = 1:size(cases, 1)
    w1 = cases{c, 1};  w2 = cases{c, 2};  txt = sprintf('%s w2/w1 = %.2f:', cases{c, 3}, w2/w1);
    for q = 1:4
        got = coplanarLegs(w1, w2, N, f, [-1 -1], cg{q}, cases{c, 3});
        ok = ok && strcmp(sort(got), sort(cases{c, 4}{q}));
        if isempty(got), got = '-'; end
        txt = [txt, sprintf('  from %d -> %s', q, got)]; %#ok<AGROW>
    end
    tab{c} = txt;
end
end

function out = coplanarLegs(w1, w2, N, f, cg1, cg2, kind)
k1 = [cg1(1)*sin(thetaOf(w1, N, f)), -cg1(2)*cos(thetaOf(w1, N, f))];
k2 = [cg2(1)*sin(thetaOf(w2, N, f)), -cg2(2)*cos(thetaOf(w2, N, f))];
if strcmp(kind, 'sum'), wH = w1 + w2; else, wH = w1 - w2; k2 = -k2; end
tH = thetaOf(wH, N, f);  out = '';
for sx = [1 -1]
    for sz = [1 -1]
        K = [sx*sin(tH), sz*cos(tH)];  s = [k1(:) k2(:)]\K(:);
        if all(s > 0)                % Cg_x ~ k_x, Cg_z ~ -k_z
            cgx = sx;  cgz = -sz;
            if cgx > 0 && cgz > 0, n = 1; elseif cgx < 0 && cgz > 0, n = 2;
            elseif cgx < 0 && cgz < 0, n = 3; else, n = 4; end
            out(end+1) = num2str(n); %#ok<AGROW>
        end
    end
end
end
