function Fs = verticalVelocityFlux(w1, w2, phi, dir2, freq, vdir)
%VERTICALVELOCITYFLUX  energy flux of the radiated beams from the vertical-velocity solution (f = 0)
% reference vertical-velocity solution of the non-rotating problem (f = 0):
% closed-form pair forcing of the w-equation and Green's-function propagator;
% beam 2 is rescaled by (cos t1/cos t2)^(1/2) so that both mother waves
% carry the same energy flux
Fs = [];  side = -vdir;  t1 = asin(w1);  t2 = asin(w2);
[psi, dF, thS] = constraintRoots(w1, w2, 1, 0, phi, dir2, freq, side);
if isempty(psi), return; end
A1 = @(q) 1i*sqrt(1/(8*pi))*sin(t1)*q.*exp(-q.^2/8);
A2 = @(q) 1i*sqrt(1/(8*pi))*sin(t2)*q.*exp(-q.^2/8);
k = linspace(0, 20, 4001).';  kk = k(2:end);
Cn = pairCoefficientsClosedForm(t1, t2, phi, dir2, freq);
den = trapz(kk, abs(A1(kk)).^2./kk);  Fs = zeros(1, numel(psi));
for r = 1:numel(psi)
    k1 = k*sin(thS)*sin(psi(r) - phi)/(sin(phi)*sin(t1));
    k2 = -freq*k*sin(thS)*sin(psi(r))/(sin(phi)*sin(t2));
    acc = zeros(size(k));
    for n = 1:4
        if freq > 0, acc = acc + Cn(n)*k1.^(n-1).*A1(k1).*k2.^(4-n).*A2(k2);
        else,        acc = acc + (-1)^n*Cn(n)*k1.^(n-1).*A1(k1).*k2.^(4-n).*conj(A2(k2)); end
    end
    acc(~(k1 >= 0 & k2 >= 0)) = 0;
    W = -2*pi*1i/(sin(t1)*sin(t2)*sin(2*thS))*acc./(k*abs(dF(r)));  W(1) = 0;
    Fs(r) = cos(t1)/cos(t2)*(cot(thS)*sin(t1))/(cot(t1)*sin(thS))*trapz(kk, abs(W(2:end)).^2./kk)/den;
end
end

function Cn = pairCoefficientsClosedForm(t1, t2, ph, s, freq)
% closed-form coefficients of the w-equation forcing of a plane-wave pair
% (non-rotating), R = sum_n Cn k1^(n-1) k2^(4-n)
wS = sin(t1) + freq*sin(t2);  w1 = sin(t1);  w2 = sin(t2);
a1 = -cot(t1)*sin(t2)*cos(ph) + s*cos(t2);
a2 = s*2*cos(t1)*cos(t2)*cos(ph)^2 - cot(t2)*cos(t2)*sin(t1)*cos(ph) - cot(t1)*cos(t1)*sin(t2)*cos(ph);
a3 = -cot(t2)*sin(t1)*cos(ph) + s*cos(t1);
Cn = zeros(1, 4);
if freq > 0
    Cn(1) = a1*(sin(t1) + 2*sin(t2));
    Cn(2) = -s*cos(t2)*wS*(a2 - a1*cos(t1)) + 2*(wS + 1/w2)*a1*sin(t1)*sin(t2)*cos(ph) + s*(wS + 1/w1)*a3*sin(t2)^2;
    Cn(3) = -cos(t1)*wS*(a2 - a3*cos(t2)) + s*2*(wS + 1/w1)*a3*sin(t1)*sin(t2)*cos(ph) + (wS + 1/w2)*a1*sin(t1)^2;
    Cn(4) = s*a3*(sin(t2) + 2*sin(t1));
else
    Cn(1) = a1*(sin(t1) - 2*sin(t2));
    Cn(2) = -s*cos(t2)*wS*(a2 - a1*cos(t1)) + 2*(wS - 1/w2)*a1*sin(t1)*sin(t2)*cos(ph) + s*(wS + 1/w1)*a3*sin(t2)^2;
    Cn(3) = -cos(t1)*wS*(a2 - a3*cos(t2)) + s*2*(wS + 1/w1)*a3*sin(t1)*sin(t2)*cos(ph) + (wS - 1/w2)*a1*sin(t1)^2;
    Cn(4) = s*a3*(2*sin(t1) - sin(t2));
end
end
