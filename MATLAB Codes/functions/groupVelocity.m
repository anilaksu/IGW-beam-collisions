function [Cgx, Cgy, Cgz] = groupVelocity(N, f, kx, ky, kz)
%GROUPVELOCITY  group velocity of an inertia-gravity wave with wavevector (kx, ky, kz)
k2 = kx^2 + ky^2 + kz^2;  om = sqrt((N^2*(kx^2 + ky^2) + f^2*kz^2)/k2);
Cgx = kx*(N^2 - om^2)/(om*k2);  Cgy = ky*(N^2 - om^2)/(om*k2);  Cgz = -kz*(om^2 - f^2)/(om*k2);
end
