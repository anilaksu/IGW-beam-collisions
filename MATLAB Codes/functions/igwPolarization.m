function [uh, vh, ph, rh] = igwPolarization(kx, ky, kz, omega, N, f, rho0, g, wh)
%IGWPOLARIZATION  polarization relations: u, v, p, rho per unit vertical velocity
% p/rho0 = (omega^2-N^2)/(omega kz) w,  u = (p/rho0)(omega kx + i f ky)/(omega^2-f^2),
% v = (p/rho0)(omega ky - i f kx)/(omega^2-f^2),  rho = i rho0 N^2/(g omega) w
pr = (omega^2 - N^2)./(omega*kz).*wh;
uh = pr.*(omega*kx + 1i*f*ky)/(omega^2 - f^2);
vh = pr.*(omega*ky - 1i*f*kx)/(omega^2 - f^2);
ph = rho0*pr;  rh = 1i*rho0*N^2/(g*omega)*wh;
bad = (kz == 0);  uh(bad) = 0;  vh(bad) = 0;  ph(bad) = 0;
end
