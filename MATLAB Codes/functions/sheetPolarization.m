function [uh, vh, ph, rh] = sheetPolarization(k, om, f)
%SHEETPOLARIZATION  polarization per unit vertical velocity (N = rho0 = g = 1)
pr = (om^2 - 1)/(om*k(3));
uh = pr*(om*k(1) + 1i*f*k(2))/(om^2 - f^2);  vh = pr*(om*k(2) - 1i*f*k(1))/(om^2 - f^2);
ph = pr;  rh = 1i/om;
end
