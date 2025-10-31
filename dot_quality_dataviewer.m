function D = dot_quality_dataviewer(S)

settings_only = false;
if ischar(S) && strcmp(S,'S')

    S               = [];
    settings_only   = true;

elseif ischar(S) && contains(S,'genscript')

    D               = genscript(S);
    return

end

try S.wait;          catch, S.wait           = true;     end
try S.view;          catch, S.view           = 'multi';  end
try S.fig{1}.type;   catch, S.fig{1}.type    = 'time';   end
try S.fold.modality; catch, S.fold.modality  = 'nirs';   end
try S.preproc;       catch, S.preproc        = {};       end


if settings_only 
    D = gencode(S)';
    return
end


D = dot_quality_dataviewer_ui(S);


function D = genscript(mode)

D = dot_pipeline_gen_init(mode);


if contains(mode, '-raw') && contains(mode, '-nirs')

    D{end+1,1}  = 'S.wait                      = true;';
    D{end+1,1}  = 'S.fold.modality             = ''nirs'';';
    D{end+1,1}  = 'S.view                      = ''multi'';';
    D{end+1,1}  = 'S.fig{1}.type               = ''time'';';
    D{end+1,1}  = 'S.fig{2}.type               = ''freq'';';
    D{end+1,1}  = 'S.preproc{1}.filter.band    = ''high'';';
    D{end+1,1}  = 'S.preproc{1}.filter.freq    = 1/128;';
    D{end+1,1}  = 'S.preproc{1}.filter.order   = 3;';
    D{end+1,1}  = 'S.preproc{1}.filter.type    = ''but'';';
    D{end+1,1}  = 'S.preproc{1}.filter.dir     = ''twopass'';';

elseif contains(mode, '-raw') && contains(mode, '-phys')

    D{end+1,1} = 'S.fold.modality                     = ''phys'';';
    D{end+1,1} = 'S.fold.chlabel                      = {''HR'',''GSR''};';
    D{end+1,1} = 'S.view                              = ''multi'';';
    D{end+1,1} = 'S.fig{1}.type                       = ''time'';';
    D{end+1,1} = 'S.fig{2}.type                       = ''freq'';';
    D{end+1,1} = 'S.fig{2}.xlim                       = [0 .5];';
    D{end+1,1}  = 'S.preproc{1}.filter.band           = ''high'';';
    D{end+1,1}  = 'S.preproc{1}.filter.freq           = 1/128;';
    D{end+1,1}  = 'S.preproc{1}.filter.order          = 3;';
    D{end+1,1}  = 'S.preproc{1}.filter.type           = ''but'';';
    D{end+1,1}  = 'S.preproc{1}.filter.dir            = ''twopass'';';

elseif contains(mode, '-preproc') && contains(mode, '-nirs')

elseif contains(mode, '-preproc') && contains(mode, '-phys')

else
    error('Requested genscript mode not recognised')
end



% Check correspondence of fields
%------------------------------------------------------------------
% dot_pipeline_gen_check(D, dot_quality_dataviewer('S'))

% Function call and output handling
%------------------------------------------------------------------
D{end+1,1}   = '';
D{end+1,1}   =  'D             = dot_quality_dataviewer(S);';

