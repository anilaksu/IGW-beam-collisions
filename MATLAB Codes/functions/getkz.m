function kz = getkz(omega, N, f, kx, ky)
%GETKZ  vertical wavenumber (negative root) for frequency omega and horizontal wavenumber (kx, ky)
kz = -sqrt(((N^2 - omega^2)/(omega^2 - f^2))*(kx^2 + ky^2));
end
