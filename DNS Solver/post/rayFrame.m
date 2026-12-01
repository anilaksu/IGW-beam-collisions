function [eh, n] = rayFrame(c)
%RAYFRAME  unit vectors across the ray c: eh horizontal (z x c), n = eh x c in the vertical plane
eh = cross([0 0 1], c(:).');  eh = eh/norm(eh);  n = cross(eh, c(:).');  n = n/norm(n);
end
