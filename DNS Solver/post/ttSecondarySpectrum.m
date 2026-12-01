function [K, W, wgt] = ttSecondarySpectrum(k1, k2, A1, A2, B1, B2, pm, side, npsi, nkap, keep)
%TTSECONDARYSPECTRUM  radiated vertical-velocity spectrum of one secondary beam
% w(x) = Re{exp(-i omega t) sum_j W_j wgt_j exp(i K_j.(x - xc))}, restricted to the part
% of the spectrum that carries the fraction keep of the flux; side = 'up' or 'dn'.
if nargin < 9, npsi = 361; end
if nargin < 10, nkap = 1500; end
if nargin < 11, keep = 0.9999; end
[Kc, Wc, wg] = coneSpectrum(k1, k2, A1, A2, B1, B2, pm, npsi, nkap, [], false);
j = 1 + strcmp(side, 'dn');  K = Kc{j};  W = Wc{j};
e = abs(W).^2.*wg;  [es, o] = sort(e, 'descend');  c = cumsum(es)/sum(es);
sel = o(1:find(c >= keep, 1));
K = K(:, sel);  W = W(sel);  wgt = wg(sel);
end
