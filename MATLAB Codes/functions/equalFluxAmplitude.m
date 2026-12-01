function a = equalFluxAmplitude(omega1, omega2, N)
%EQUALFLUXAMPLITUDE  vertical-velocity amplitude ratio A2/A1 for equal energy flux
% two Gaussian tube beams with the same width and horizontal wavenumber carry
% the same energy flux P = <E>|Cg| pi sigma^2 when
%   (A2/A1)^2 = omega2 sqrt(N^2 - omega1^2) / (omega1 sqrt(N^2 - omega2^2)),
% independently of f (<E> ~ (N^2-f^2)/(omega^2-f^2) A^2 and
% |Cg| ~ (omega^2-f^2) sqrt(N^2-omega^2)/(omega kappa sqrt(N^2-f^2)))
a = sqrt(omega2*sqrt(N^2 - omega1^2)/(omega1*sqrt(N^2 - omega2^2)));
end
