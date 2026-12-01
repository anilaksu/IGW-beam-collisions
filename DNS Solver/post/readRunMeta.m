function M = readRunMeta(runDir)
%READRUNMETA  grid, parameters and mother waves of a simulation (meta.json of IGWBeamDNS)
% Minimal reader of the fields used by the post-processing (no jsondecode, R2015a):
% M.Nx, Ny, Nz, Lx, Ly, Lz, f, N, nu, kappa, x, y (columns), z (column, from top to
% bottom), wz (quadrature weights in z), dA (horizontal area element), omegas
% (harmonic frequencies), window (averaging window), input (struct of the input
% parameters, numeric where possible), and M.beam(i) with the fields omega, k, cg, xc,
% xg, sigma, len, amp, profile, distance and sigma_h (horizontal width of sheet-like
% beams, 0 otherwise).  M.dir is the run folder and M.name its name.
txt = fileread(fullfile(runDir, 'meta.json'));
for f = {'Nx', 'Ny', 'Nz', 'Lx', 'Ly', 'Lz', 'f', 'N', 'nu', 'kappa'}
    M.(f{1}) = jsonNumber(txt, f{1});
end
M.z = jsonArray(txt, 'z').';  M.wz = jsonArray(txt, 'zweights').';
M.omegas = jsonArray(txt, 'harmonic_omegas');  M.window = jsonArray(txt, 'harmonic_window');
M.x = (0:M.Nx - 1).'*M.Lx/M.Nx;  M.y = (0:M.Ny - 1).'*M.Ly/M.Ny;  M.dA = M.Lx*M.Ly/(M.Nx*M.Ny);
inp = regexp(txt, '"input":\s*\{([^\}]*)\}', 'tokens', 'once');  inp = inp{1};
kv = regexp(inp, '"(\w+)":\s*"([^"]*)"', 'tokens');
M.input = struct();
for i = 1:numel(kv)
    v = str2double(kv{i}{2});  if isnan(v), v = kv{i}{2}; end
    M.input.(kv{i}{1}) = v;
end
bs = regexp(txt, '"beams":\s*\[(.*?)\]\s*,\s*"harmonic', 'tokens', 'once');
bl = regexp(bs{1}, '\{[^\}]*\}', 'match');
for i = 1:numel(bl)
    b = bl{i};
    B.omega = jsonNumber(b, 'omega');  B.k = jsonArray(b, 'k');  B.cg = jsonArray(b, 'cg');
    B.xc = jsonArray(b, 'xc');  B.xg = jsonArray(b, 'xg');
    B.sigma = jsonNumber(b, 'sigma');  B.len = jsonNumber(b, 'length');  B.amp = jsonNumber(b, 'amp');
    p = regexp(b, '"profile":\s*"(\w+)"', 'tokens', 'once');
    if isempty(p), B.profile = 'gauss'; else, B.profile = p{1}; end
    B.distance = inputValue(M.input, sprintf('beam%d_distance', i), 2.5);
    B.sigma_h = 0;
    if strcmp(B.profile, 'sheet'), B.sigma_h = inputValue(M.input, sprintf('beam%d_sigma_h', i), 0); end
    M.beam(i) = B;
end
[~, M.name] = fileparts(runDir);  M.dir = runDir;
end

function v = jsonNumber(s, key)
t = regexp(s, ['"' key '":\s*"?([-+0-9.eE]+)'], 'tokens', 'once');
v = str2double(t{1});
end

function a = jsonArray(s, key)
t = regexp(s, ['"' key '":\s*\[([^\]]*)\]'], 'tokens', 'once');
a = sscanf(strrep(t{1}, ',', ' '), '%f').';
end

function v = inputValue(in, key, def)
if isfield(in, key), v = in.(key); else, v = def; end
end
