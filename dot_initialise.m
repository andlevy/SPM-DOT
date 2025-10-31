function D = dot_initialise(S)

% dot_initialise - Load and prepare fNIRS and physiology data for analysis.
%
% FORMAT: D = dot_initialise(S)
%
% INPUT:
%   S               - Settings structure with fields:
%       .SubID          - Subject ID (string or numeric)
%       .nirs.path      - Path to fNIRS data
%       .nirs.expr      - Regex to match fNIRS files
%       .nirs.format    - Format of fNIRS data (e.g., 'snirf', 'nirs')
%       .phys.path      - Path to physiology data
%       .phys.expr      - Regex to match physiology files
%       .phys.format    - Format of physiology data (e.g., 'acq')
%       .start.path     - Path to start-time `.mat` file
%       .start.expr     - Regex to locate the start-time file
%       .events.path    - Path to event file
%       .events.expr    - Regex to locate events `.mat` file
%       .save.path      - Directory to save output
%       .save.name      - Name for the saved output (no extension)
%       .merge          - Logical. If true, merge aligned nirs/phys data.
%
% OUTPUT:
%   D - If S.merge is true:
%           Struct with fields:
%      .Y{r} refers to run r and includes:
%                   .y        - [T × C] timeseries data matrix (T: timepoints, C: channels)
%                   .modality - [1 × C] cell array: modality name per channel
%                   .chnum    - [1 × C] numeric channel IDs
%                   .chtype   - [1 × C] cell array: signal types (e.g. HbO, GSR)
%                   .chlabel  - [1 × C] cell array: human-readable channel labels
%                   .chbad    - [1 × C] logical array: 1 = marked bad
%                   .chdist   - [1 × C] cell array: source-detector distances (if available)
%                   .chloc    - [3 × C] matrix: 3D channel positions (x, y, z)
%                   .custom   - [1 × C] cell array: additional metadata
%                   .time     - [T × 1] time vector (in seconds, aligned to task start)
%                   .units    - [1 × C] cell array: units of each channel (e.g. 'μM')
%               .SubID -
%               .save -
%
%    .modalityinfo.nirs - Table containing metadata about the fNIRS recording:
%       .modality      - Modality type (e.g., 'nirs')
%       .original_file - File path of the original input file
%       .mode          - Acquisition mode (e.g., 'intensity', 'OD', etc.)
%       .nlambda       - Number of wavelengths used
%       .nchrom        - Number of chromophores (if applicable)
%       .nchannel      - Total number of measurement channels
%       .chromlabel    - Labels for chromophores (e.g., 'HbO', 'HbR')
%       .lambdalabel   - Labels for wavelengths (e.g., 760 nm, 850 nm)
%       .SD            - Source-detector structure including positions, pairs, etc.
%
% and/or:
%
%   .modalityinfo.phys - Table containing metadata about the physiology recording:
%       .modality     - Modality label (e.g., 'phys')
%       .original_file- Path to the raw physiology file
%       .device       - Device model or ID (if available)
%       .devicename   - Human-readable device name
%       .acq_date     - Acquisition date (if available)
%       .acq_time     - Acquisition start time (if available)
%
%     Helps track device-specific or session-specific acquisition metadata.

%   .startinfo - Struct array capturing recording start times for each run:
%       .nirs         - Start time of fNIRS recording (string or datetime)
%       .phys         - Start time of physiology recording (string or datetime)
%       .sync         - Start time of task sync trigger (datetime)
%       .phys_secs    - Start time of physiology (in seconds from midnight)
%       .nirs_secs    - Start time of fNIRS (in seconds from midnight)
%       .exp          - Start time of experiment (if available)
%       .exp_secs     - Start time of experiment (in seconds from midnight)
%
%     These values are used to align recordings in a common temporal frame.
%
%   .eventsinfo - Struct array containing experimental condition timing per run:
%       .EventName   - [1 × C] array of condition names (e.g. {'StimA', 'StimB', ...})
%       .EventCode   - [1 × C] numeric or string codes assigned to each condition
%       .Onsets      - [1 × C] cell array of onset vectors (in seconds relative to sync)
%       .Durations   - [1 × C] cell array of duration vectors (same length as onsets)
%       .Params      - Struct of parametric modulators for each condition (optional)
%
%     This structure follows the SPM-style convention used in fMRI/fNIRS GLMs,
%     and is used to model task events in later analysis stages.
%   
%   .pipeline - A table recording execution history for this subject/run:
%       .Timestamp     - Date and time when the step was executed
%       .Process       - Name of the processing stage (e.g., 'initialise')
%       .FunctionCall  - Function used (e.g., 'dot_initialise')
%       .S             - Snapshot of the settings structure used
%       .InputFile     - Input file(s) for the step
%       .OutputFile    - Output file(s) produced by the step
%
%     This provides a traceable audit of pipeline steps for reproducibility and debugging.
%   
%   .fileinfo - Table tracking saved files that are not contained within D and their storage details:
%       .VariableName  - Name of the variable saved to disk
%       .Description   - Brief description of the variable’s role or content
%       .Path          - Full path to the saved file
%
%     Useful for referencing saved content across processing steps or verifying outputs.
%
%   .save - Structure specifying where the output is saved:
%       .path   - Directory where the `.mat` file is written
%       .name   - Filename used when saving the dataset
%
%     Used internally for saving and by later processes to locate subject data.
%
%   .SubID - Subject identifier (numeric or string)
%       Used to track subject-specific data across pipeline stages.

% Else:
%           Cell array:
%               D{1} - fNIRS struct (data, metadata, events, start times)
%               D{2} - Physio struct (data, metadata, events, start times)
%
% NOTES:
%   - Start times are read from a `.mat` file with fields: `start.nirs`, `start.phys`, `start.exp` in 'hh:mm:ss.sss' format.
%   - Events must be stored in a struct with fields: `names`, `onsets`, `durations`.
%   - If merging, time vectors are adjusted to clock time and interpolated to a common time base (fNIRS-aligned).
%   - Use `dot_initialise('S')` to return a template settings structure.
%   - Use `dot_initialise('genscript')` to generate a starter script for batch processing.

settings_only = false;
if ischar(S) && strcmp(S,'S')

    S               = [];
    settings_only   = true;

elseif ischar(S) && contains(S,'genscript')

    D               = genscript(S);
    return

end

try S.SubID;        catch, S.SubID       = [];       end
try S.merge;        catch, S.merge       = false;    end
try S.nirs.path;    catch, S.nirs.path   = '';       end
try S.nirs.expr;    catch, S.nirs.expr   = '';       end
try S.nirs.format;  catch, S.nirs.format = '';       end
try S.phys.path;    catch, S.phys.path   = '';       end
try S.phys.expr;    catch, S.phys.expr   = '';       end
try S.phys.format;  catch, S.phys.format = '';       end
try S.start.path;   catch, S.start.path  = '';       end
try S.start.expr;   catch, S.start.expr  = '';       end
try S.events.path;  catch, S.events.path = '';       end
try S.events.expr;  catch, S.events.expr = '';       end
try S.save.path;    catch, S.save.path   = '';       end
try S.save.name;    catch, S.save.name   = '';       end

if settings_only 
    D = gencode(S)';
    return
end

% Start information
%==========================================================================

% Load up start times data
%--------------------------------------------------------------------------
startpaths              = cellstr(spm_select('FPList',S.start.path,S.start.expr));
nsessions               = numel(startpaths);

for s = 1:nsessions

    tmp               = load(startpaths{s});
    fnames            = fieldnames(tmp.start);

    for f = 1:numel(fnames)
        startinfo(s).(fnames{f})  = tmp.start.(fnames{f});
    end

    % Convert start times to seconds from the start of the day
    %---------------------------------------------------------
    if isfield(startinfo(s),'phys') && ~isempty(startinfo(s).phys)
        startinfo(s).phys      = string(startinfo(s).phys);
        startinfo(s).phys_secs = sum(sscanf(startinfo(s).phys, '%d:%d:%f').*[3600; 60; 1]);
    else
        startinfo(s).phys      = [];
        startinfo(s).phys_secs = [];
    end

    if isfield(startinfo(s),'nirs') && ~isempty(startinfo(s).nirs)
        startinfo(s).nirs      = string(startinfo(s).nirs);
        startinfo(s).nirs_secs = sum(sscanf(startinfo(s).nirs, '%d:%d:%f').*[3600; 60; 1]);
    else
        startinfo(s).nirs_secs = [];
    end

    if isfield(startinfo(s),'exp') && ~isempty(startinfo(s).exp)
        startinfo(s).exp       = string(startinfo(s).exp);
        startinfo(s).exp_secs  = sum(sscanf(startinfo(s).exp, '%d:%d:%f').*[3600; 60; 1]); %(Start Exp S)
    else
        startinfo(s).exp      = [];
        startinfo(s).exp_secs = [];
    end

    disp(['fNIRS (s): ', num2str(startinfo(s).nirs_secs)]);
    disp(['Phys (s): ',  num2str(startinfo(s).phys_secs)]);
    disp(['Sync (s): ',  num2str(startinfo(s).exp_secs)]);

end

% Events information
%==========================================================================

% custom code for natalie
%--------------------------------------------------------------------------
onsetspaths          = cellstr(spm_select('FPList',S.events.path,S.events.expr));

for s = 1:nsessions

    onsets               = load(onsetspaths{s});
    eventsinfo(s)        = table2struct(dot_struct_init('eventsinfo'));

       eventsinfo(s).Factor    = onsets.factor;
    for o = 1:numel(onsets.names)
        eventsinfo(s).EventName(o) = onsets.names{o};
        eventsinfo(s).EventCode(o) = o;
        eventsinfo(s).Onsets{o}    = onsets.onsets{o};
        eventsinfo(s).Durations{o} = onsets.durations{o};
     
    end

end


% Load up fNIRS data
%--------------------------------------------------------------------------
if ~isempty(S.nirs.path)

    [N,nirs] = eval(['dot_initialise_nirs_' S.nirs.format '(S)']);

end

% Load up phys data
%--------------------------------------------------------------------------
if ~isempty(S.phys.path)
    
    [P,phys] = eval(['dot_initialise_phys_' S.phys.format '(S)']);

end


if S.merge

    % Align nirs and phys
    %======================================================================
    % Adjust time vectors so in clock space
    %---------------------------------------------------------
    clock_phys  = P.time + start_phys_secs;
    clock_nirs  = N.time + start_nirs_secs;
    clock_start = start_exp_secs;

    % Establish end point
    %--------------------------------------------
    if clock_phys(end) > clock_nirs(end)
        clock_end = clock_nirs(end);
    elseif clock_phys(end) < clock_nirs(end)
        clock_end = clock_phys(end);
    end

    % Crop data so start and end time points match
    %---------------------------------------------
    crop_phys   = clock_phys >= clock_start & clock_phys <= clock_end;
    crop_nirs   = clock_nirs >= clock_start & clock_nirs <= clock_end;

    P.y         = P.y(crop_phys,:);
    P.time      = P.time(crop_phys);
    P.time      = P.time +start_phys_secs -clock_start;

    N.y         = N.y(crop_nirs,:);
    N.time      = N.time(crop_nirs);
    N.time      = N.time +start_nirs_secs - clock_start;

    assert(length(N.y) == length(N.time))
    assert(length(P.y) == length(P.time))

    % Interpolate to physiology to fNIRS data
    %----------------------------------------------
    P.y    = interp1(P.time, P.y, N.time, 'linear');
    
    % Check for nans in interpolation
    assert(~any(isnan(P.y(:))))
    assert(~any(isnan(N.y(:))))

    N.time  = N.time - N.time(1);
    P.time  = N.time;
    P.rt    = N.rt;
    P.fs    = N.fs;

    % Append nirs and phys data
    %---------------------------------------------
    Y           = dot_struct_flat(N,P);

    % Package
    %----------------------------------------------
    D            = dot_struct_init('D');
    D.Y          = Y;
    D.nirs       = nirs;
    D.phys       = phys;
    D.save.path  = S.save.path;
    D.save.name  = S.save.name;
    D.SubID      = S.SubID;
    D            = dot_struct_fill('D',D);
    D            = dot_save(D);

else

    % Package
    %----------------------------------------------
    D{1}                    = dot_struct_init('D');
    D{1}.Y                  = N;
    D{1}.modalityinfo.nirs  = nirs;
    D{1}.eventsinfo         = eventsinfo;
    D{1}.startinfo          = startinfo;
    D{1}.save.path          = S.save.path;
    D{1}.save.name          = ['nirs' S.save.name];
    D{1}.SubID              = S.SubID;
    D{1}                    = dot_struct_fill('D',D{1});
    D{1}                    = dot_save(D{1});

    if exist('P','var') && ~isempty('P')
        D{2}                    = dot_struct_init('D');
        D{2}.Y                  = P;
        D{2}.modalityinfo.phys  = phys;
        D{2}.eventsinfo         = eventsinfo;
        D{2}.startinfo          = startinfo;
        D{2}.save.path          = S.save.path;
        D{2}.save.name          = ['phys' S.save.name];
        D{2}.SubID              = S.SubID;
        D{2}                    = dot_struct_fill('D',D{2});
        D{2}                    = dot_save(D{2});
    end
end

function D = genscript(mode)

D{1,1} = 'S = [];';

if contains(mode,'-default','IgnoreCase',true)


        % Settings
        %------------------------------------------------------------------
        D{end+1,1}  = 'S.SubID       = SubID;';
        D{end+1,1}  = 'S.merge       = false;';
        D{end+1,1}  = 'S.nirs.path   = fullfile(SDirs{iS},''1_RAW'',''fnirs'');';
        D{end+1,1}  = 'S.nirs.expr   = ''.*.nirs'';';
        D{end+1,1}  = 'S.nirs.format = ''nirs'';';
        D{end+1,1}  = 'S.phys.path   = fullfile(SDirs{iS},''1_RAW'',''phys'');';
        D{end+1,1}  = 'S.phys.expr   = ''.*.phys'';';
        D{end+1,1}  = 'S.phys.format = ''phys'';';
        D{end+1,1}  = 'S.start.path  = fullfile(SDirs{iS},''1_RAW'',''events'');';
        D{end+1,1}  = 'S.start.expr  = [''^Sub'' SubID ''.*_start.mat''];';
        D{end+1,1}  = 'S.events.path = fullfile(SDirs{iS},''1_RAW'',''events'');';
        D{end+1,1}  = 'S.events.expr = [''^Sub'' SubID ''.*_events.mat''];';
        D{end+1,1}  = 'S.save.path   = fullfile(SDirs{iS},''2_PROC'');';
        D{end+1,1}  = 'S.save.name   = [''dot_Sub'' SubID ''.mat''];';

        % Check correspondence of fields
        %------------------------------------------------------------------
        dot_pipeline_gen_check(D, dot_initialise('S'))

        % Function call and output handling
        %------------------------------------------------------------------
        D{end+1,1}   = '';
        D{end+1,1}   =  'D             = dot_initialise(S);';
        D{end+1,1}   =  'N             = D{1}; % nirs data';
        D{end+1,1}   =  'P             = D{2}; % phys data';

elseif contains(mode,'-nirsonly','IgnoreCase',true)

        % Settings
        %------------------------------------------------------------------
        D{end+1,1}  = 'S.SubID       = SubID;';
        D{end+1,1}  = 'S.merge       = false;';
        D{end+1,1}  = 'S.nirs.path   = fullfile(SDirs{iS},''1_RAW'',''fnirs'');';
        D{end+1,1}  = 'S.nirs.expr   = ''.*.nirs'';';
        D{end+1,1}  = 'S.nirs.format = ''nirs'';';
        D{end+1,1}  = 'S.phys.path   = '''';';
        D{end+1,1}  = 'S.phys.expr   = '''';';
        D{end+1,1}  = 'S.phys.format = '''';';
        D{end+1,1}  = 'S.start.path  = fullfile(SDirs{iS},''1_RAW'',''events'');';
        D{end+1,1}  = 'S.start.expr  = [''^Sub'' SubID ''.*_start.mat''];';
        D{end+1,1}  = 'S.events.path = fullfile(SDirs{iS},''1_RAW'',''Events'');';
        D{end+1,1}  = 'S.events.expr = [''^Sub'' SubID ''.*_events.mat''];';
        D{end+1,1}  = 'S.save.path   = fullfile(SDirs{iS},''2_PROC'');';
        D{end+1,1}  = 'S.save.name   = [''dot_Sub'' SubID ''.mat''];';

        % Check correspondence of fields
        %------------------------------------------------------------------
        dot_pipeline_gen_check(D, dot_initialise('S'))

        % Function call and output handling
        %------------------------------------------------------------------
        D{end+1,1}   = '';
        D{end+1,1}   =  'D             = dot_initialise(S);';
else
    error('Requested genscript mode not recognised')

end


