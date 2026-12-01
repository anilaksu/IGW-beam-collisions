function th = thetaOf(om, N, f)
%THETAOF  inclination theta of the wavevector to the vertical, sin^2(theta) = (om^2 - f^2)/(N^2 - f^2)
th = asin(sqrt((om.^2 - f^2)./(N^2 - f^2)));
end
