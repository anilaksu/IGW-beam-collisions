function Fs = cauchyFlux(w1, w2, f, phi, dir2, freq, vdir, nk, kmax)
%CAUCHYFLUX  energy flux of the radiated beams from the Cauchy-integral solution
% energy flux (normalized by that of beam 1) of the radiated beam(s), for
% mother waves carrying the same energy flux:
% Cramer's-rule forcing of each plane-wave pair + Cauchy-residue propagator,
% integrated over broadband sheet-beam spectra of the mother waves
if nargin < 8 || isempty(nk), nk = 4001; end          % quadrature points of the sheet spectra
if nargin < 9 || isempty(kmax), kmax = 20; end         % spectral cut-off
Fs = [];  side = -vdir;
[psi, dF, thS] = constraintRoots(w1, w2, 1, f, phi, dir2, freq, side);
if isempty(psi), return; end
t1 = thetaOf(w1, 1, f);  t2 = thetaOf(w2, 1, f);  oS = w1 + freq*w2;
A1 = @(q) 1i*sqrt(1/(8*pi))*sin(t1)*q.*exp(-q.^2/8);
A2 = @(q) 1i*sqrt(1/(8*pi))*sin(t2)*q.*exp(-q.^2/8);
k = linspace(0, kmax, nk).';
e1 = [-sin(t1), 0, cos(t1)];  e2 = [-sin(t2)*cos(phi), -sin(t2)*sin(phi), dir2*cos(t2)];
pref = 1/(1 - f^2)*(-2*pi*1i)/(sin(t1)*sin(t2)*sin(2*thS));
den = sheetFlux(A1(k), k, e1, w1, f);  Fs = zeros(1, numel(psi));
c2 = den/sheetFlux(A2(k), k, e2, w2, f);          % |amplitude|^2 of beam 2 for equal energy flux
c = pairCoeffs(e1, e2, w1, w2, freq, f);
for r = 1:numel(psi)
    k1 = k*sin(thS)*sin(psi(r) - phi)/(sin(phi)*sin(t1));
    k2 = -freq*k*sin(thS)*sin(psi(r))/(sin(phi)*sin(t2));
    Rp = c(1)*k2.^3 + c(2)*k1.*k2.^2 + c(3)*k1.^2.*k2 + c(4)*k1.^3;
    if freq > 0, Gk = Rp.*A1(k1).*A2(k2); else, Gk = Rp.*A1(k1).*conj(A2(k2)); end
    Gk(~(k1 >= 0 & k2 >= 0)) = 0;
    W = pref*Gk./(k*abs(dF(r)));  W(1) = 0;
    eS = [sin(thS)*cos(psi(r)), sin(thS)*sin(psi(r)), -side*cos(thS)];
    Fs(r) = c2*sheetFlux(W, k, eS, oS, f)/den;
end
end

function c = pairCoeffs(e1, e2, w1, w2, pm, f)
t = [0.5 1 1.5 2];  Rv = zeros(4, 1);
for i = 1:4, Rv(i) = pairForcing(t(i)*e1, e2, w1, w2, pm, f, 'cramer'); end
c = ([ones(4, 1), t.', (t.').^2, (t.').^3]\Rv).';
end

function F = sheetFlux(W, k, e, om, f)
% mean energy flow rate of a uniform beam w = int_0^inf W(k) e^{ik eta} dk
[u, v, ~, r] = sheetPolarization(e, om, f);  ed = abs(u)^2 + abs(v)^2 + 1 + abs(r)^2;
cg = [e(1)*(1 - om^2), e(2)*(1 - om^2), -e(3)*(om^2 - f^2)]/om;
kk = k(2:end);  F = 2*pi*ed*norm(cg)*trapz(kk, abs(W(2:end)).^2./kk);
end
