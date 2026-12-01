function G = tubeGeometry(w1, w2, N, f, kap, a2, up1, up2)
%TUBEGEOMETRY  nondimensional (N = 1) geometry of two colliding tube beams
% beam 1: horizontal direction 0, beam 2: horizontal direction a2;
% up = +1 (upward) or -1 (downward); equal horizontal wavenumbers kap
t1 = thetaOf(w1, N, f);  t2 = thetaOf(w2, N, f);
G.k1 = kap*[1, 0, -up1*cot(t1)];
G.k2 = kap*[cos(a2), sin(a2), -up2*cot(t2)];
G.xi1 = [cos(t1), 0, up1*sin(t1)];
G.xi2 = [cos(t2)*cos(a2), cos(t2)*sin(a2), up2*sin(t2)];
G.kp = G.k1 + G.k2;  G.km = G.k1 - G.k2;
G.thS = thetaOf(w1 + w2, N, f);
if abs(w1 - w2) > f, G.thD = thetaOf(abs(w1 - w2), N, f); else, G.thD = NaN; end
G.M = 2*eye(3) - G.xi1(:)*G.xi1(:).' - G.xi2(:)*G.xi2(:).';
end
