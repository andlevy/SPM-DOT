function D = dot_preproc_cardiac_detect(S)

dot_banner('progress',mfilename)

% Get data
%--------------------------------------------------------------------------
D         = dot_load(S);
[Y,folds] = dot_struct_unflat(D.Y,{'modality','chlabel'});
ch_idx    = find(strcmpi(folds,[S.modality 'x' S.cardiac_type]));

assert(length(ch_idx)==1,'There should be only one cardiac data channel for R peak detection')

y         = Y(ch_idx).y;
t         = Y(ch_idx).time;
fs        = 1./(t(2)-t(1));


% Preprocess data
%--------------------------------------------------------------------------
yf = y;
if ~isempty(S.preproc{1})
     yf = dot_preproc(S,y,t);
end
% 
%     for p = 1:numel(S.preproc)
%         process = char(fieldnames(S.preproc{p}));
% 
%         switch process
%             case 'filter'
%                 F  = S.preproc{p}.filter;
%                 yf = dot_filter(F, yf', fs)';
%         end
%     end
% end

% Detect R peaks
%--------------------------------------------------------------------------
switch S.detectmethod
    case 'physio_automatched'

        c                       = yf;
        dt                      = t(2) - t(1);
        thresh_min              = .5;
        max_heart_rate_bpm      = 90;
        minPulseDistance        = floor((1/(max_heart_rate_bpm/60))/dt);
        methodPeakDetection     = 'correlation';
        verbose.level           = 0;
        verbose.fig_handles     = [];
        [cpulse, verbose]       = tapas_physio_get_cardiac_pulses_auto_matched(...
            c,t,thresh_min,minPulseDistance,verbose,methodPeakDetection);

end

% Assess performance
%--------------------------------------------------------------------------
if S.assess
    posthoc_cpulse_select.percentile   = 80; % percentile of beat-2-beat interval histogram that constitutes the "average heart beat duration" in the session
    posthoc_cpulse_select.upper_thresh = 33; % minimum exceedance (in %) from average heartbeat duration to be classified as missing heartbeat
    posthoc_cpulse_select.lower_thresh = 33; % minimum reduction (in %) from average heartbeat duration to be classified an abundant heartbeat
    ons_secs.cpulse                    = cpulse';
    ons_secs.t                         = t;
    ons_secs.c                         = c;
    [ons_secs, outliersHigh, outliersLow, verbose] = ...
        tapas_physio_correct_cardiac_pulses_manually(ons_secs, ...
        posthoc_cpulse_select, verbose);
end


% Save
%--------------------------------------------------------------------------
ctimes                           = struct();
ctimes.rtimes                    = cpulse;
ctimes.time                      = t;
ctimes.c                         = c;
ctimes.P.thresh_min              = thresh_min;
ctimes.P.max_heart_rate_bpm      = max_heart_rate_bpm;
ctimes.P.minPulseDistance        = minPulseDistance;
ctimes.P.methodPeakDetection     = methodPeakDetection;
sname                            = fullfile(S.save_cardiac.path,[S.save_cardiac.name '.mat']);
if ~exist(S.save_cardiac.path,'dir')
    mkdir(S.save_cardiac.path)
end
save(sname,"ctimes")


i = size(D.fileinfo,1) +1;
D.fileinfo.("Variable Name"){i}       = 'ctimes';
D.fileinfo.("Description"){i}         = 'R peak detection'; 
D.fileinfo.("Path"){i}                = sname;

D                                     = dot_save(D,S);

dot_banner('complete',mfilename)

function dat =  dot_filter(S, dat, Fs, ignoreWarnings)

Fp  = S.freq;

if isequal(S.type, 'fir')
    type = 'fir';
else
    type = 'but';
end

N   = S.order;
dir = S.dir;

instabilityfix = 'reduce';

if nargin < 4, ignoreWarnings = false; end
if ignoreWarnings, ws = warning('off'); end

switch S.band
    case 'low'
        dat = ft_preproc_lowpassfilter(dat,Fs,Fp,N,type,dir,instabilityfix);
    case 'high'
        dat = ft_preproc_highpassfilter(dat,Fs,Fp,N,type,dir,instabilityfix);
    case 'bandpass'
        dat = ft_preproc_bandpassfilter(dat,Fs,Fp,N,type,dir,instabilityfix);
    case 'stop'
        dat = ft_preproc_bandstopfilter(dat,Fs,Fp,N,type,dir,instabilityfix);
end

if ignoreWarnings, warning(ws); end

