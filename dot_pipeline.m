function dot_pipeline(S,sid)

% An automatic pipeline generating helper function



% Configure saving details
%--------------------------------------------------------------------------
if nargin == 1 % intial call else a recursive call

    % Extract save information
    %----------------------------------------------------------------------
    saveinfo   = S.save;
    masterinfo = S.master;
    datainfo   = S.data;

    S          = rmfield(S,{'save','master','data'});

    % Check save specified correctly
    %----------------------------------------------------------------------
    assert(all(ismember(fieldnames(saveinfo),{'name','path'})),...
        'S.save incorrectly specified')

    % Check function name is allowable
    %----------------------------------------------------------------------
    assert(isvarname(saveinfo.name), 'Name "%s" is not a valid function name.', saveinfo.name);

    % Check only one call type
    %--------------------------------------------------------------------------
    mode = fieldnames(S);
    if numel(mode) > 1
        error('dot_pipeline supports only one mode of specification - specify only process or pipeline')
    else
        mode = mode{:};
    end

    % Create save path (if needed)
    %----------------------------------------------------------------------
    if ~exist(saveinfo.path,'dir')
        mkdir(saveinfo.path)
        fprintf('Created directory: %s', saveinfo.path)
    end

    % Create or get master pipeline
    %----------------------------------------------------------------------
    mastername = fullfile(masterinfo.path,[masterinfo.name '.m']);
    if ~exist(mastername,"file") || strcmpi(masterinfo.mode,'create')

        mid = fopen(mastername, 'w');
        if mid == -1
            error('Cannot open master pipeline file for writing: %s',  mastername);
        else
            fprintf('Initiliased Master Pipeline - %s \n',masterinfo.name);
        end

        add_path(mid,datainfo)

    else

        mid = fopen(mastername, 'a');
        if mid == -1
            error('Cannot open master pipeline file for writing: %s',  mastername);
        else
            fprintf('Opened Master Pipeline - %s \n',masterinfo.name);
        end

    end

    % Initialise pipeline
    %----------------------------------------------------------------------
    scriptname = fullfile(saveinfo.path,[saveinfo.name '.m']);
    guidename  = fullfile(saveinfo.path,['GUIDE_' saveinfo.name '.txt']);

    % Check if pipeline already exists
    %----------------------------------
    if exist(scriptname,'file')
        message = sprintf('A pipeline named "%s" already exists.\nDo you want to overwrite it?', scriptname);
        choice = questdlg(message, ...
            'Confirm Overwrite', ...
            'Yes', 'No', 'No');
        if strcmp(choice,'No')
            return
        end
    end

    % Create pipeline script
    %-----------------------
    sid = fopen(scriptname, 'w');
    if sid == -1
        error('Cannot open file for writing: %s', scriptname);
    else
        fprintf('Initiliased Pipeline - %s \n',saveinfo.name)
    end

    % Create accompanying guide
    %---------------------------
    gid = fopen(guidename, 'w');
    if gid == -1
        error('Cannot open file for writing: %s', scriptname);
    else
        fprintf('Initiliased Pipeline Guide - %s \n',saveinfo.name)
    end

    % Add function header
    %--------------------
    add_header(sid,saveinfo.name,S.process);

    % add first or second level operations
    %----------------------------------------------------------------------
    add_level(sid,S.process);

end

% Create pipeline
%--------------------------------------------------------------------------
switch mode

    case 'process'

        for p = 1:numel(S.process)
            if p == 1
                S.process(1).mode = [S.process(1).mode '-first'];

            end
            add_process(sid,gid,S.process(p))
        end

    case 'pipeline'

    otherwise

        error('mode not recognised')

end

% Add call to master pipeline
%--------------------------------------------------------------------------
add_master(mid,saveinfo.name,S.process)

% Finish
%--------------------------------------------------------------------------
add_footer(sid,extractfield(S.process,'function'))

fclose(sid);
fclose(gid);
fclose(mid);
fclose all

% edit(scriptname)
edit(mastername)
%% ************************************************************************
%                           Subroutines
%**************************************************************************
function level = identify_level(process)
first_list = {
    'initialise'
    'rename'
    'quality_dataviewer'
    'preproc_spatial_registration'
    'preproc_conv'
    'preproc_conv_intensity2od'
    'preproc_motion'
    'preproc_motion_hmrwavelet'
    'preproc_filter'
    'preproc_calc'
    'preproc_downsample'
    'preproc_merge'
    'glm_first_data'
    'glm_first_regressor'
    'glm_first_condition'
    'glm_first_contrast'
    'glm_first_design'
    'glm_first_estimate'
    };

second_list = {
    'glm_second_design'
    'glm_second_estimate'
    };

if all(ismember(process,first_list))
    level = 1;
elseif ismember(process,second_list)
    level = 2;
else
    error('Requested function is not recognised or is not supported for automatic pipeline creation')
end


function add_header(sid,fname,process)

level = identify_level(extractfield(process,'function'));

if level ==  2

    fprintf(sid,['function ' fname '(GDir,SDirs,idxSub) \n']);
    fprintf(sid, '%% Automatically generated pipeline script\n');
    fprintf(sid, '%% Generated on %s\n\n', datestr(now));
    fprintf(sid,'\n\n\n');
    fprintf(sid,'if nargin < 3 || isempty(idxSub)\n');
    fprintf(sid,'idxSub = 1:numel(SDirs);\n');
    fprintf(sid,'end \n');

else

    fprintf(sid,['function ' fname '(SDirs,idxSub) \n']);
    fprintf(sid, '%% Automatically generated pipeline script\n');
    fprintf(sid, '%% Generated on %s\n\n', datestr(now));
    fprintf(sid,'\n\n\n');
    fprintf(sid,'if nargin < 2 || isempty(idxSub)\n');
    fprintf(sid,'idxSub = 1:numel(SDirs);\n');
    fprintf(sid,'end \n');

end

function add_level(sid,process)

level = identify_level(extractfield(process,'function'));

fprintf(sid, 'nSub = numel(SDirs); \n');
if level == 1

    fprintf(sid, 'for iS = idxSub \n \n');
    indent(sid)
    fprintf(sid, 'SubID = extractAfter(SDirs{iS}, ''Subject'');\n');

end

function add_footer(sid,process)
level = identify_level(process);

if level == 1
    fprintf(sid,'\n end');
end

function add_process(sid,gid,process)

try process.mode; catch, process.mode = 'default'; end

S = eval(['dot_' process.function '(''genscript ' process.mode ''')'] );

% Add  settings
%--------------------------------------------------------------------------
fprintf(sid,'\n');
indent(sid); fprintf(sid,'%s %s\n','%', process.function);
indent(sid); fprintf(sid,'%s %s \n','%', repmat('-',1,60));

for s = 1:numel(S)
    indent(sid)
    fprintf(sid,'%s \n',S{s});
end

% Add help information to guide
%--------------------------------------------------------------------------
H = help(['dot_' process.function]);
fprintf(gid,H);

function add_master(mid,scriptname,process)

level = identify_level(extractfield(process,'function'));

% add comment
fprintf(mid,'%s \n',['%%    ' scriptname]);
fprintf(mid,'%s %s \n','%', repmat('=',1,60));

% add call
if level == 1

    fprintf(mid,'idxSub = 1; \n');
    fprintf(mid,'%sidxSub = 1:numel(SDirs); \n','%');
    fprintf(mid,'%s(SDirs,idxSub); \n',scriptname);

elseif level == 2
    fprintf(mid,'idxSub = 1:numel(SDirs); \n');
    % fprintf(mid,'%sidxSub = 1:numel(SDirs); \n','%');
    fprintf(mid,'%s(GDir,SDirs,idxSub); \n',scriptname);
end

function add_path(mid,datainfo)
fprintf(mid,'addpath(''%s'')\n',fileparts(which('dot_paths')));
fprintf(mid,'S                 = [];\n');
fprintf(mid,'S.addpaths        = true;\n');
fprintf(mid,'S.datapaths       = true;\n');
fprintf(mid,'S.data_dir        = "%s";\n',datainfo.path);
fprintf(mid,'[DDir,SDirs,GDir] = dot_paths(S);\n');
fprintf(mid,'\n\n\n');

function indent(fid)
fprintf(fid,'    ');