function D = dot_preproc_motion(S)

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S = [];
    settings_only = true;
elseif ischar(S) && contains(S,'genscript')
    D = genscript(S);
    return
end

try S.process; catch, S.process = 'hmrwavelet'; end

if settings_only
    D = gencode(S)';
    return
end


dot_banner('progress',mfilename)
D = eval(['dot_preproc_motion_' S.process '(S);']);
D = dot_save(D,S,'m');
dot_banner('complete',mfilename)


function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

if contains(mode,'-default')

    % Settings
    D{end+1,1}      = 'S.process   = ''hmrwavelet'';';
    dot_pipeline_gen_check(D, dot_preproc_motion('S'))
    E               = dot_preproc_motion_hmrwavelet(mode);
    E(end)          = [];
    D               = dot_pipeline_gen_join(D,E);
    D{end+1,1}      = '';
    D{end+1,1}      = 'D = dot_preproc_motion(S);';
    
end

