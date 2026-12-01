function [U, V] = uvFromP(M, P, omega)
%UVFROMP  horizontal velocity of a time-harmonic free wave from its pressure
% Outside the forcing regions the linear inviscid horizontal momentum equations give,
% for q = Re{Q exp(-i omega t)} (rho0 = 1),
%   -i omega U - f V = -dP/dx,   f U - i omega V = -dP/dy,
% so U = (i omega Px - f Py)/(f^2 - omega^2) and V = (i omega Py + f Px)/(f^2 - omega^2),
% with the horizontal derivatives taken spectrally (periodic in x and y).  Used when only
% w and p of a secondary harmonic are stored (harmonic_reduced = 1).
kx = 2*pi*[0:ceil(M.Nx/2) - 1, -floor(M.Nx/2):-1].'/M.Lx;
ky = 2*pi*[0:ceil(M.Ny/2) - 1, -floor(M.Ny/2):-1]/M.Ly;
Ph = fft(fft(P, [], 1), [], 2);
Px = ifft(ifft(bsxfun(@times, 1i*kx, Ph), [], 1), [], 2);
Py = ifft(ifft(bsxfun(@times, 1i*ky, Ph), [], 1), [], 2);
d = M.f^2 - omega^2;
U = (1i*omega*Px - M.f*Py)/d;  V = (1i*omega*Py + M.f*Px)/d;
end
