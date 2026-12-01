function E = tubeEnvelope(X, Y, Z, xi, sig)
%TUBEENVELOPE  Gaussian envelope of a tube beam with axis direction xi
s = X*xi(1) + Y*xi(2) + Z*xi(3);
E = exp(-((X - s*xi(1)).^2 + (Y - s*xi(2)).^2 + (Z - s*xi(3)).^2)/(2*sig^2));
end
