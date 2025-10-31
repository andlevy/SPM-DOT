function dot_banner(mode,fnname)

wid  = 72;
time = spm('time');

switch mode
    case 'progress'
        str = sprintf('DOT1: %s (in progress)', fnname);
        lch = '=';

    case 'complete'
        str = sprintf('DOT1: %s (complete)', fnname);
        lch = '=';
end


fprintf('%s', str);
fprintf('%s',repmat(' ',1,wid-length([str,time])))
fprintf('%s\n',time)
fprintf('%s',repmat(lch,1,wid)),fprintf('\n')
