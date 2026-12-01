function coverImageFigure(runDir, tc, P, name, dark)
%COVERIMAGEFIGURE  cover image: secondary wave near the N cut-off radiated by colliding beams
% Portrait render (21 x 28 cm) of the time-resolved simulation runDir at the window centred on
% tc: wavefronts of the secondary wave (instantaneous vertical velocity at omega_s, filtered
% around its horizontal carrier; isosurfaces +-0.3 of its maximum, red and blue) and of the two
% colliding mother waves (instantaneous vertical velocity, isosurfaces +-0.5 of their maxima,
% omega_1 gold, omega_2 silver), tapered smoothly inside the box, without axes, on a dark (dark = true) or white background.
% Written as P.figDir/<name>.jpg.  In Octave it needs an OpenGL toolkit (qt; xvfb-run without
% display).  Compatible with MATLAB R2015a and Octave.
if nargin < 5, dark = true; end
if exist('OCTAVE_VERSION', 'builtin') && ~strcmp(graphics_toolkit(), 'qt')
    try, graphics_toolkit('qt'); catch, end
end
M = readRunMeta(runDir);  b1 = M.beam(1);  b2 = M.beam(2);  xc = b1.xc;  om = M.input.segment_omega;
X = M.x - xc(1);  Y = M.y - xc(2);  Z = M.z - xc(3);  bx = [3.4 2.4];
mx = find(abs(X) <= bx(1));  my = find(abs(Y) <= bx(1));  mz = find(abs(Z) <= bx(2));  [zs, o] = sort(Z(mz));  mz = mz(o);
zu = (-bx(2):0.03:bx(2)).';
kx = 2*pi/M.Lx*[0:ceil(M.Nx/2) - 1, -floor(M.Nx/2):-1];  ky = 2*pi/M.Ly*[0:ceil(M.Ny/2) - 1, -floor(M.Ny/2):-1];
[KX, KY] = ndgrid(kx, ky);  kc = b1.k(1:2) + b2.k(1:2);  flt = exp(-((KX - kc(1)).^2 + (KY - kc(2)).^2)/(2*2.5^2));
sg = load(fullfile(M.dir, 'segments.txt'));  [~, k] = min(abs((sg(:, 2) + sg(:, 3))/2 - tc));  t = (sg(k, 2) + sg(k, 3))/2;
f = fopen(sprintf('%s/seg_w_%03d.c64', M.dir, sg(k, 1)));  a = fread(f, inf, 'single');  fclose(f);
Q = reshape(complex(a(1:2:end), a(2:2:end)), M.Nx, M.Ny, M.Nz + 1);  Q = ifft2(bsxfun(@times, fft2(Q), flt));
F = permute(smooth3(zint(real(Q(mx, my, mz)*exp(-1i*om*t)), zs, zu), 'gaussian', [5 5 5]), [2 1 3]);
B = cell(1, 2);
for q = 1:2
    Wm = readHarmonic(M.dir, M, 'w', q - 1);  Wm = real(Wm(mx, my, mz)*exp(-1i*M.omegas(q)*t));
    Bq = permute(smooth3(zint(Wm, zs, zu), 'gaussian', [3 3 3]), [2 1 3]);  B{q} = Bq/max(abs(Bq(:)));
end
[XX, YY, ZZ] = meshgrid(X(mx), Y(my), zu);
tp = exp(-(sqrt(XX.^2 + YY.^2)/3.2).^8 - (ZZ/2.3).^8);        % smooth taper inside the box
for q = 1:2, B{q} = B{q}.*tp; end
F = F.*tp;
if dark, bg = [0.02 0.03 0.07]; else, bg = [1 1 1]; end
h = figure('Color', bg, 'Units', 'centimeters', 'Position', [1 1 21 28], 'Visible', 'off', 'InvertHardcopy', 'off');
a = axes('Position', [0 0 1 1], 'Color', bg);  hold(a, 'on')
m = max(abs(F(:)));
iso(XX, YY, ZZ, B{1}, 0.5, [1.00 0.78 0.28]);  iso(XX, YY, ZZ, B{1}, -0.5, [0.80 0.50 0.10]);
iso(XX, YY, ZZ, B{2}, 0.5, [0.88 0.90 0.94]);  iso(XX, YY, ZZ, B{2}, -0.5, [0.55 0.60 0.68]);
iso(XX, YY, ZZ, F, 0.30*m, [0.90 0.10 0.16]);  iso(XX, YY, ZZ, F, -0.30*m, [0.10 0.40 0.95]);
axis(a, 'equal');  axis(a, 'off');  axis(a, [-bx(1) bx(1) -bx(1) bx(1) -bx(2) bx(2)]);
view(a, 40, 12);  camtarget(a, [0 0 -0.4]);  camlight('headlight');  camlight(60, 50);  camlight(-120, 10);  lighting gouraud;  camzoom(2.1)
saveFigure(h, P, name, 21, 28);
end

function G = zint(F, zs, zu)
s = size(F);  A = reshape(permute(F, [3 1 2]), s(3), []);  A = interp1(zs, A, zu, 'pchip');
G = permute(reshape(A, numel(zu), s(1), s(2)), [2 3 1]);
end

function iso(X, Y, Z, V, lev, col)
if lev >= max(V(:)) || lev <= min(V(:)), return; end
fv = isosurface(X, Y, Z, V, lev);
if isempty(fv.faces), return; end
patch(fv, 'FaceColor', col, 'EdgeColor', 'none', 'AmbientStrength', 0.3, 'DiffuseStrength', 0.8, ...
      'SpecularStrength', 0.6, 'SpecularExponent', 18, 'BackFaceLighting', 'lit');
end
