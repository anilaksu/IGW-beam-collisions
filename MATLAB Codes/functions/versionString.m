function s = versionString()
%VERSIONSTRING  MATLAB or Octave version string
if exist('OCTAVE_VERSION', 'builtin'), s = ['Octave ' OCTAVE_VERSION]; else, s = ['MATLAB ' version]; end
end
