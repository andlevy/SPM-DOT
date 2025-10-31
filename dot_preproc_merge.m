function  D  = dot_preproc_merge(S)

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    D               = genscript(S);
    return
end


if settings_only
    D = gencode(S)';
    return
end

dot_banner('progress',mfilename)
M  = dot_load(S);
nD = numel(M);

% Grab time parameters for each dataset
%--------------------------------------------------------------------------
for s = 1:numel(M{1}.Y)

    time        = {}; clock       = {}; modality    = {}; start       = [];
    rt          = [];

    for d = 1:nD


        time{d,1}        = M{d}.Y(s).time;
        modality{d,1}    = char(fieldnames(M{d}.modalityinfo));
        mod_info{d,1}    = M{d}.modalityinfo.(modality{d,1})(s);
        start_info{d,1}  = M{d}.startinfo(s);
        events_info{d,1} = M{d}.eventsinfo(s);

        if s ==1
            sub_info{d,1}    = M{d}.subjectinfo;
            pipeline{d,1}    = M{d}.pipeline;
            file_info{d,1}   = M{d}.fileinfo;
            figs{d,1}        = M{d}.figs;
            subid{d,1}       = M{d}.SubID;
        end

        start(d,1)       = M{d}.startinfo(s).([modality{d,1} '_secs']);
        rt(d,1)          = time{d}(2) - time{d}(1);
        clock{d,1}       = time{d,1}  + start(d,1);
        clock_end(d,1)   = clock{d,1}(end);
        clock_start(d,1) = clock{d,1}(1);

        Y(d)             = M{d}.Y(s);

    end

    % Crop data
    %==========================================================================
    exp_start = M{d}.startinfo(s).exp_secs;

    % Get crop points
    %--------------------------------------------------------------------------
    crop_start = exp_start;%max(clock_start);
    crop_end   = min(clock_end);

    % % Check crop point is prior to exp start point
    % %--------------------------------------------------------------------------
    % if crop_start > exp_start
    % warning(['data cropping is after start of experiment this needs to be ' ...
    %     'accounted for in design matrix construction'])
    % end

    for d = 1:nD

        crop{d,1} = clock{d,1} >= crop_start & clock{d,1} <= crop_end;
        Y(d).y    = Y(d).y(crop{d,1},:);
        Y(d).time = Y(d).time(crop{d,1},:);
        Y(d).time = Y(d).time - Y(d).time(1);

    end

    % Interpolate to slowest modality
    %--------------------------------------------------------------------------
    [~,i] = max(rt);
    time0 = Y(i).time;
    for d = 1:nD
        if ~isequal(Y(d).time,time0)
            Y(d).y      = interp1(Y(d).time,Y(d).y,time0,"makima");
            Y(d).time   = time0;
        end
    end

    Y = dot_struct_flat(Y);

    % Merge and Package
    %----------------------------------------------------------------------
    if s == 1
        D                   = dot_struct_init('D');
    end
    % Y
    %---------------
    D.Y(s)                 = Y;

    % modalityinfo
    %---------------
    for d = 1:nD
        D.modalityinfo.(modality{d})(s) = mod_info{d};
    end

    % startinfo
    %--------------
    if isequal(start_info{:})
        D.startinfo(s) = start_info{1};
    else
        error('start_info must be identical between datasets')
    end

    % eventsinfo
    %--------------
    if isequal(events_info{:})
        if s == 1
            D.eventsinfo = events_info{1};
        else
            D.eventsinfo(s, :) = events_info{1};
        end
    else
        error('events_info must be identical between datasets')
    end


end

% subjectinfo
%--------------
if isequal(sub_info{:})
    D.subjectinfo = sub_info{1};
else
    error('subject_info must be identical between datasets')
end



% pipeline
%------------
pipe = pipeline{1};
for d = 2:nD
    pipe = [pipe;pipeline{d}];
end
D.pipeline = pipe;

% fileinfo
%-------------
file = file_info{1};
for d = 2:nD
    file = [file;file_info{d}];
end
D.fileinfo = file;

% figs
%-------------
fig = figs{1};
for d = 2:nD
    fig = [fig;figs{d}];
end
D.figs = fig;

% SubID
%--------------
if isequal(subid{:})
    D.SubID = subid{1};
else
    error('SubID must be identical between datasets')
end

% D.save.path         = S.save.path;
% D.save.name         = S.save.name;
D                   = dot_struct_fill('D',D);
D                   = dot_save(D,S,'m');

dot_banner('complete',mfilename)
% % % Align nirs and phys
% %========================================================================
% start               = spm_select('FPList',S.start_path,S.start_expr);
% start               = load(start);
% start               = start.start;
%
% % Convert start times to seconds from the start of the day
% %---------------------------------------------------------
% SPS = sum(sscanf(start.phys, '%d:%d:%f').*[3600; 60; 1]); %(Start Phys S)
% disp(['Phys (s): ', num2str(SPS)]);
% SNS = sum(sscanf(start.nirs, '%d:%d:%f').*[3600; 60; 1]); %(Start Nirs S)
% disp(['fNIRS (s): ', num2str(SNS)]);
% SES  = sum(sscanf(start.exp, '%d:%d:%f').*[3600; 60; 1]); %(Start Exp S)
% disp(['Sync (s): ', num2str(SES)]);

% % Adjust time vectors so in clock space
% %---------------------------------------------------------
% clock_phys  = P.time + SPS;
% clock_nirs  = N.time + SNS;
% clock_start = SES;
%
% % Establish end point
% %--------------------------------------------
% if clock_phys(end) > clock_nirs(end)
%     clock_end = clock_nirs(end);
% elseif clock_phys(end) < clock_nirs(end)
%     clock_end = clock_phys(end);
% end
%
% % Crop data so start and end time points match
% %---------------------------------------------
% crop_phys   = clock_phys >= clock_start & clock_phys <= clock_end;
% crop_nirs   = clock_nirs >= clock_start & clock_nirs <= clock_end;
%
% P.y         = P.y(crop_phys,:);
% P.time      = P.time(crop_phys);
% P.time      = P.time +SPS -clock_start;
%
% N.y         = N.y(crop_nirs,:);
% N.time      = N.time(crop_nirs);
% N.time      = N.time +SNS - clock_start;
%
% assert(length(N.y) == length(N.time))
% assert(length(P.y) == length(P.time))
%
% % Interpolate to physiology to fNIRS data
% %----------------------------------------------
% P.y    = interp1(P.time, P.y, N.time, 'linear');
% % Check for nans in interpolation
% assert(~any(isnan(P.y(:))))
% assert(~any(isnan(N.y(:))))
%
% N.time  = N.time - N.time(1);
% P.time  = N.time;
% P.rt    = N.rt;
% P.fs    = N.fs;
%
% % Append nirs and phys data
% %---------------------------------------------
% Y           = dot_struct_flat(N,P);

function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

% if contains(mode,'-default')

D{end+1,1} = 'S.save.path     = fullfile(SDirs{iS},''3_GLM'');';
D{end+1,1} = 'S.save.name     = [''mergedot_Sub'' SubID ''.mat''];';

% end

D{end+1,1} = '';
D{end+1,1} = 'D              = dot_preproc_merge(S);';


