function A = readData(file)
%READDATA  numeric table of a text file written by the post-processing of the
% numerical simulations (lines starting with # are comments)
fid = fopen(file, 'r');
if fid < 0, error('readData: cannot open %s', file); end
line = fgetl(fid);  nc = 0;
while ischar(line)
    if ~isempty(line) && line(1) ~= '#', nc = numel(sscanf(line, '%f')); break; end
    line = fgetl(fid);
end
frewind(fid);
c = textscan(fid, repmat('%f', 1, nc), 'CommentStyle', '#', 'CollectOutput', true);
fclose(fid);
A = c{1};
end
