function C = dnsColours()
%DNSCOLOURS  colours and colour maps of the figures of the simulations
C.blue = [0.122 0.306 0.612];  C.red = [0.710 0.090 0.169];  C.orange = [0.910 0.639 0.239];
C.sponge = [0.702 0.345 0.024];
C.rdbu = divergingMap([0.020 0.188 0.380], [0.404 0.000 0.122], 256);
t = linspace(0, 1, 256).';                                   % yellow-orange-brown
C.ylorbr = interp1([0 0.25 0.5 0.75 1], [1 1 0.898; 0.996 0.890 0.569; 0.996 0.600 0.161; 0.800 0.298 0.008; 0.400 0.145 0.024], t);
C.magmaR = interp1([0 0.2 0.45 0.7 1], [1 1 1; 0.988 0.773 0.533; 0.871 0.290 0.408; 0.447 0.122 0.506; 0 0 0.016], t);
C.rdbu = min(max(C.rdbu, 0), 1);  C.ylorbr = min(max(C.ylorbr, 0), 1);  C.magmaR = min(max(C.magmaR, 0), 1);
end
