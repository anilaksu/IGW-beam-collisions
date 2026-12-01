function logMessage(fid, varargin)
%LOGMESSAGE  print to the screen and to the log file
fprintf(varargin{:});  fprintf(fid, varargin{:});
end
