function [kind, ifreq, pm, side, zoff] = phaseRuns(name)
%PHASERUNS  measurement surface of the phase of the secondary beam of a simulation
% kind 'plane' (horizontal plane at z_c + zoff) or 'cyl' (cylinder r = 2.5); ifreq: index
% of the harmonic; pm: +1 sum, -1 difference; side 'up' or 'dn'.  Profile variants
% (suffixes _sech, _sg) use the entry of the Gaussian run; 'sheet_phi90_up' is the
% upward beam of the run sheet_phi90.
name = regexprep(name, '_(sech|sg)$', '');
if strncmp(name, 'pedal_phi', 9), kind = 'plane'; ifreq = 2; pm = 1; side = 'dn'; zoff = -1.2;
elseif strncmp(name, 'ref_phi', 7) || strcmp(name, 'conical_headon'), kind = 'plane'; ifreq = 2; pm = 1; side = 'dn'; zoff = -1.8;
elseif strncmp(name, 'dif_up', 6), kind = 'cyl'; ifreq = 3; pm = -1; side = 'up'; zoff = [];
elseif strncmp(name, 'dif_dn', 6), kind = 'cyl'; ifreq = 3; pm = -1; side = 'dn'; zoff = [];
elseif strcmp(name, 'sheet_phi90'), kind = 'plane'; ifreq = 2; pm = 1; side = 'dn'; zoff = -1.2;
elseif strcmp(name, 'sheet_phi90_up'), kind = 'plane'; ifreq = 2; pm = 1; side = 'up'; zoff = 1.2;
else, error('phaseRuns: unknown run %s', name);
end
end
