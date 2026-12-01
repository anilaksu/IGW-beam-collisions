function [Ta, Tb] = cvTotalTable(runs)
%CVTOTALTABLE  rows of Table CVBudget: steady energy balances in the control volume of cvBox.m
% Reads post/wide/<run>_cvtotal.mat (run_cv_total.sh: cvBox, controlVolumeTotal, cvTheory) and
% prints, normalized by the nominal energy flux P_omega1 of the omega_1 beam,
% (a) the secondary wave of each collision (omega_1 + omega_2 for configurations A and B,
%     omega_1 - omega_2 for U and D): nonlinear power input P_NL, its ratio to the theory,
%     fractions radiated through dV and dissipated in V (simulation and theory), imbalance,
%     and the fraction fV of the collision region inside V;
% (b) the whole field: mother waves (F_in, P_H, F_out, Phi, P_NL), all stored secondary
%     waves (P_NL, F_dV, Phi), sum of P_NL over the components and imbalance eps_V relative to
%     the power supplied to V.
% The theoretical power input P_NL,th of the secondary wave is the radiated flux of the theory
% for the nominal mother waves (dnsPostWide.m, section 6), which does not depend on V.
% Compatible with MATLAB R2015a and Octave.
if nargin < 1
    runs = {'wideA_phi30', 'wideA_phi60', 'wideA_phi90', 'wideU_phi120', 'wideU_phi150', 'wideD_phi90', ...
            'wideD_phi120', 'wideA_phi120', 'wideD_phi60', 'wideB_phi30', 'wideB_phi60'};
end
PNLth = containers.Map(...                % P_NL,th/P_omega1 of the theory (radiated flux; dnsPostWide.m [6])
    {'wideA_phi30', 'wideA_phi60', 'wideA_phi90', 'wideA_phi120', 'wideB_phi30', 'wideB_phi60', ...
     'wideU_phi120', 'wideU_phi150', 'wideD_phi60', 'wideD_phi90', 'wideD_phi120'}, ...
    {17.0e-3, 17.3e-3, 17.6e-3, 0.117e-3, 1.83e-3, 0.208e-3, 12.2e-3, 16.6e-3, 0.555e-3, 15.6e-3, 16.9e-3});
here = fileparts(mfilename('fullpath'));  if isempty(here), here = pwd; end
Ta = zeros(numel(runs), 10);  Tb = zeros(numel(runs), 11);
fprintf('(a) %-13s %8s %8s %6s | %6s %6s | %6s %6s | %6s | %5s | box\n', 'run', 'P_NL', 'P_NL,th', 'ratio', 'rad', 'radth', 'dis', 'disth', 'eps', 'fV');
for i = 1:numel(runs)
    S = load(fullfile(here, 'wide', [runs{i} '_cvtotal.mat']));  B = S.B;
    if any(runs{i}(5) == 'UD'), n = B.id.d; else, n = B.id.s; end
    P = B.PNL(n);  th = PNLth(runs{i});
    Ta(i, :) = [P, th, P/th, B.F(n)/P, B.theory.frad, B.Phi(n)/P, B.theory.fdiss, B.eps(n)/P, B.fV, 0];
    fprintf('(a) %-13s %8.3e %8.3e %6.2f | %5.1f%% %5.1f%% | %5.1f%% %5.1f%% | %5.1f%% | %5.2f | %s\n', runs{i}, P, th, P/th, ...
            100*B.F(n)/P, 100*B.theory.frad, 100*B.Phi(n)/P, 100*B.theory.fdiss, 100*B.eps(n)/P, B.fV, mat2str(B.box, 3));
end
fprintf('(b) %-13s %6s %6s %6s %6s %9s | %9s %9s %9s | %9s %7s\n', 'run', 'F_in', 'P_H', 'F_out', 'Phi', 'P_NL', 'P_NL,sec', 'F_sec', 'Phi_sec', 'sumP_NL', 'eps/in');
for i = 1:numel(runs)
    S = load(fullfile(here, 'wide', [runs{i} '_cvtotal.mat']));  B = S.B;
    m = 1:2;  s = 3:numel(B.PNL);  supply = sum(B.Fin(m)) + sum(B.PH(m));
    Tb(i, :) = [sum(B.Fin(m)), sum(B.PH(m)), sum(B.Fout(m)), sum(B.Phi(m)), sum(B.PNL(m)), ...
                sum(B.PNL(s)), sum(B.F(s)), sum(B.Phi(s)), B.PNLsum, B.epsTot/supply, supply];
    fprintf('(b) %-13s %6.3f %6.3f %6.3f %6.3f %9.2e | %9.2e %9.2e %9.2e | %9.1e %6.2f%%\n', runs{i}, Tb(i, 1:9), 100*Tb(i, 10));
end
end
