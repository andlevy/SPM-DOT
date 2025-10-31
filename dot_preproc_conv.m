function D = dot_preproc_conv(S)

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S = [];
    settings_only = true;
elseif ischar(S) && contains(S,'genscript')
    D = genscript(S);
    return
end

try S.process; catch, S.process = 'intensity2od'; end

if settings_only
    D = gencode(S)';
    return
end


dot_banner('progress',mfilename)
D = eval(['dot_preproc_conv_' S.process '(S);']);
D = dot_save(D,S,'c');
dot_banner('complete',mfilename)


function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

if contains(mode,'-intensity2od')

    D{end+1,1}      = 'S.process   = ''intensity2od'';';
    dot_pipeline_gen_check(D, dot_preproc_conv('S'))
    E               = dot_preproc_conv_intensity2od(mode);
    E(end)          = [];

elseif contains(mode,'-od2conc')

    D{end+1,1}      = 'S.process   = ''od2conc'';';
    dot_pipeline_gen_check(D, dot_preproc_conv('S'))
    E               = dot_preproc_conv_od2conc(mode);
    E(end)          = [];

end

D               = dot_pipeline_gen_join(D,E);
D{end+1,1}      = '';
D{end+1,1}      = 'D = dot_preproc_conv(S);';

