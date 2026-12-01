function hw = halfWidth(psi, W, lev)
%HALFWIDTH  largest |psi| (deg) at which the normalized weight exceeds a level
hw = max(abs(psi(W > lev)))*180/pi;
end
