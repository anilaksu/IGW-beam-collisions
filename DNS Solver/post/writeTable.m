function writeTable(file, A, header)
%WRITETABLE  numeric table as text with a comment header (read by readData of main.m)
fid = fopen(file, 'w');  fprintf(fid, '# %s\n', header);
fmt = [strjoin(repmat({'%.8g'}, 1, size(A, 2)), ' ') '\n'];
fprintf(fid, fmt, A.');  fclose(fid);
end
