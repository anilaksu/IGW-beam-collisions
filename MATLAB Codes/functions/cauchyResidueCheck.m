function e = cauchyResidueCheck(omS, f)
%CAUCHYRESIDUECHECK  Cauchy residue of one horizontal mode vs the radiating ODE solution
% one horizontal mode: w = int G e^{ik_z z}/(omS^2 - D^2) dk_z by the Cauchy
% residue (causal pole) vs the radiating solution of the equivalent ODE
% (f^2 - omS^2) w'' - (N^2 - omS^2) kap^2 w = |k|^2-weighted forcing
N = 1;  kap = 1.3;  s0 = 0.7;  z = 6;
cotT = sqrt((N^2 - omS^2)/(omS^2 - f^2));  m = kap*cotT;
Rz = @(zz) exp(-zz.^2/(2*s0^2));                           % forcing profile R(z)
Rh = @(kz) sqrt(2*pi)*s0*exp(-kz.^2*s0^2/2);               % its transform
% Cauchy residue, z -> +inf: w = -i Rh(-m) e^{-imz} / (2 m (omS^2 - f^2))
wC = -1i*Rh(-m)*exp(-1i*m*z)/(2*m*(omS^2 - f^2));
% Green's function of (f^2-omS^2) w'' + (omS^2-f^2) m^2 w = R with outgoing
% (upward energy, phase e^{-imz}) radiation condition
zz = linspace(-8*s0, 8*s0, 4001);
wG = trapz(zz, Rz(zz).*(-1i/(2*m*(omS^2 - f^2))).*exp(-1i*m*(z - zz)));
e = abs(wC - wG)/abs(wG);
end
