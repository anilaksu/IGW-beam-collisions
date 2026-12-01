function reportCheck(fid, txt, ok)
%REPORTCHECK  print PASS/FAIL line of a self-check
if ok, tag = 'PASS'; else, tag = 'FAIL'; end
logMessage(fid, '    [%s] %s\n', tag, txt);
end
