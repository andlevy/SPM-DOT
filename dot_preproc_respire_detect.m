function D = dot_preproc_respire_detect(S)

dot_banner('progress',mfilename)

% Get data
%--------------------------------------------------------------------------
D         = dot_load(S);
[Y,folds] = dot_struct_unflat(D.Y,{'modality','chlabel'});
ch_idx    = find(strcmpi(folds,[S.modality 'x' S.cardiac_type]));

assert(length(ch_idx)==1,'There should be only one respiration data channel')

y         = Y(ch_idx).y; 
t         = Y(ch_idx).time;
% fs        = 1./(t(2)-t(1));

% Preprocess data
%--------------------------------------------------------------------------
% yf = y;
if ~isempty(S.preproc{1})
    yf = dot_preproc(S,y,t);
    % 
    % for p = 1:numel(S.preproc)
    %     process = char(fieldnames(S.preproc{p}));
    % 
    %     switch process
    %         case 'filter'
    % 
    %             F  = S.preproc{p}.filter;
    %             yf = dot_filter(F, yf', fs)';
    % 
    %         case 'normalise'
    % 
    %            yf = yf/max(abs(yf)); 
    % 
    %         case 'rescale'
    % 
    %             yf = rescale(yf,S.preproc{p}.rescale.range(1),S.preproc{p}.rescale.range(2));
    % 
    %         case 'detrend'
    % 
    %             F  = S.preproc{p}.detrend;
    %             yf = dot_detrend(F,yf);
    % 
    %         case 'despike'
    %             F  = S.preproc{p}.despike;
    %             yf = dot_despike(F,yf,1./fs);
    % 
    %         case 'movmean'
    %             yf = movmean(yf,fs*S.preproc{p}.movmean.window);
    % 
    %         case 'movzscore'
    % 
    %             window_size = S.preproc{p}.movzscore.window *fs;
    %             mov_mean = movmean(yf, window_size, 'Endpoints', 'shrink');
    %             mov_std  = movstd(yf, window_size, 'Endpoints', 'shrink');
    %             mov_std(mov_std == 0) = 1;
    %             yf      = (yf - mov_mean) ./ mov_std;
    % 
    %         case 'outlier'
    % 
    %             F  = S.preproc{p}.outlier;
    %             yf = dot_outlier(F,yf);
    % 
    %         case 'smooth'
    %             yf = smoothdata(yf,S.preproc{p}.smooth.method,S.preproc{p}.smooth.window*fs);
    %         case 'hampel'
    %             [yf, outliers] = hampel(yf,fs*S.preproc{p}.hampel.window,S.preproc{p}.hampel.sigma);
    %         otherwise
    %             error('Requested process not recognised')
    % 
    %     end
    % end
end





% figure
% hold on
% plot(rescale(y(1:(60*fs)),-1,1))
% plot(rescale(yf(1:(60*fs)),-1,1))
% 
% figure
% hold on
% plot(t,y,'k','LineWidth',2)
% plot(t,yf,'r--','LineWidth',2)
% 
% Fs = 1000;
% 

% win             = 100;
% yfs     = movmean(yf,Fs*(win/1000));
% yfs     = rescale(yfs,-1,1);





% yb = yf;
% for iter = 1
%     dt         = t(2) - t(1);
%     minsep     = floor(1/(30/60)/dt);
%     yb         = rescale(yb,-1,1);
%     idx_UP     = find(islocalmax(yb,'MinProminence',.2,'MinSeparation',minsep));
%     idx_LOW    = find(islocalmax(-yb,'MinProminence',.2,'MinSeparation',minsep));
% 
%     figure
%     hold on
%     plot(yb)
%     plot(idx_UP,yb(idx_UP),'o')
%     plot(idx_LOW,yb(idx_LOW),'o')
% 
%     idx_TM     = [];
%     for i = 1:length(idx_UP)
%         j = find(idx_LOW > idx_UP(i),1,"first");
%         if  (idx_LOW(j)-idx_UP(i))/fs <5 & (idx_LOW(j)-idx_UP(i))/fs > 1
%             idx_TM(end+1,:) = [idx_UP(i) idx_LOW(j)];
%         end
%     end
% 
%     bf = [];
%     for i = 1:length(idx_TM)
%         try
%             bf(:,end+1) = rescale(yb(idx_TM(i,1)-2*fs:idx_TM(i,1)+2*fs),-1,1);
%               % bf(:,end+1) = yf(idx_TM(i,1)-1*fs:idx_TM(i,1)+2*fs);
%         end
%     end
% 
% 
% bf = bf - mean(bf(1:1000,:),1);
%     figure;
%     hold on
%     plot(bf)
%     plot(mean(bf,2),'k','LineWidth',2)
%     drawnow
%     yb = rescale(tapas_physio_conv(yf(:),bf(:),'symmetric'),-1,1);
% 
% end
% bf = mean(bf,2);
% 
% 
% [correlation,x,y] = tapas_physio_corrcoef12(bf,bf);
% yx = xcorr(x, flipud(yf));
% yx = [yx(1000:length(yf))];
% 
% figure
% hold on
% plot(rescale(yf,-1,1))
% plot(rescale(yx,-1,1))
% 
% plot(rsp_rate)
% 
% 
% 
% btime = t(idx_UP);
% % btime = fillmissing(btime,'linear');
% bpm   = 1./diff(btime)*60;
% bpmi  = interp1(btime(2:end),bpm,t,'makima');
% bpmi  = fillmissing(bpmi,'linear');
% 
% 
% bpm   = 1./(brip*60);
% % dy = length(rsp_rate)-length(bpmi);
% % corr(brip(1:end-1),rsp_rate(:))
% 
% figure;
% plot(bpmi)
% hold on
% plot(rsp_rate)
% 
% 
% figure
% hold on
% plot(yf)
% plot(i,yf(i),'o')
% Detect R peaks
%--------------------------------------------------------------------------
switch S.detectmethod
    case 'physio_automatched'

        dt                      = t(2) - t(1);
        thresh_min              = .1;
        max_heart_rate_bpm      = 25;
        minPulseDistance        = floor((1/(max_heart_rate_bpm/60))/dt);
        methodPeakDetection     = 'correlation';
        verbose.level           = 0;
        verbose.fig_handles     = [];
        rmax               = tapas_physio_get_cardiac_pulses_auto_matched(...
            yf,t,thresh_min,minPulseDistance,verbose,methodPeakDetection);
        rmin               = tapas_physio_get_cardiac_pulses_auto_matched(...
            -yf,t,thresh_min,minPulseDistance,verbose,methodPeakDetection);
        
        [~, imax] = ismember(rmax, t);
        [~, imin] = ismember(rmin, t);

   

        % % refine
        % %--------------
        % del         = yf(imin)>0;
        % rmin(del)   = [];
        % imin(del)   = [];
        % 
        % del         = yf(imax)<0;
        % rmax(del)   = [];
        % imax(del)   = [];
        % figure
        % hold on
        % for i = 1:length(imax)
        % 
        %     j    = find(imin > imax(i),1,"first");
        %     dur  = t(imin(j)) - t(imax(i));
        % 
        %     if dur > 6
        %         haha = 1;
        %         span = imax(i):imax(i)+dur*fs;
        %         figure
        %         hold on
        %         plot(yf(span))
        %         plot(1,yf(imax(i)),'o')
        %         plot(imin(j)-imax(i),yf(imin(j)),'o')
        % 
        % 
        %     end
        % end

end

% Save
%--------------------------------------------------------------------------
rtimes                           = struct();
rtimes.rmax                      = rmax;
rtimes.rmin                      = rmin;
rtimes.imax                      = imax;
rtimes.imin                      = imin;
rtimes.time                      = t;
rtimes.r                         = y;
rtimes.rf                        = yf;
% rtimes.P.thresh_min              = thresh_min;
% rtimes.P.max_heart_rate_bpm      = max_heart_rate_bpm;
% rtimes.P.minPulseDistance        = minPulseDistance;
% rtimes.P.methodPeakDetection     = methodPeakDetection;
sname                            = fullfile(S.save_resp.path,[S.save_resp.name '.mat']);
if ~exist(S.save_resp.path,'dir')
    mkdir(S.save_resp.path)
end
save(sname,"rtimes")

i                                 = size(D.fileinfo,1) +1;
D.fileinfo.("Variable Name"){i}   = 'rtimes';
D.fileinfo.("Description"){i}     = 'respiration detection'; 
D.fileinfo.("Path"){i}            = sname;
D                                 = dot_save(D,S);

dot_banner('complete',mfilename)

% nMax                = numel(rmax);
% nMin                = numel(rmin);
% maxFr               = max(abs(yf));
% 
% % interpolate minima an maxima...as in Birn et al., 2006
% ampmax        = interp1(rmax, y(imax), t, 'linear', 'extrap');
% ampmin        = interp1(rmin, y(imin), t, 'linear', 'extrap');
% 
% % Interpolate breath duration, but don't extrapolate
% durationBreath  = diff(rmin);
% brip            = interp1(rmin(2:end), durationBreath, t,'makima');
% brip            = fillmissing(brip,"makima");
% yh              =  1./brip*60;
% 
% interpRv        = (ampmax - ampmin);
% interpRvt       = interpRv./brip;
% 
% % load('rsp_rvt_data.mat')
% figure
% hold on
% plot(interpRvt)
% plot(rsp_rvt)
% corr(interpRvt(2:end),rsp_rvt')
% % find nearest neighbor in time vector for sample points, to take
% % these interpolated samples
% iTimeSample = zeros(nSamples,1);
% for iSample = 1:nSamples
%     [~, iTimeSample(iSample)] = min(abs((t - sample_points(iSample))));
% end
% 
% rv = interpRv(iTimeSample);
% rvt = interpRvt(iTimeSample);
        
        
% figure
% hold on
% plot(t,yf)
% plot(rmin,yf(imin),'o')
% plot(rmax,yf(imax),'o')
% 
% load('rsp_rate_data.mat')
% figure
% hold on
% plot(yh(10*60*fs:20*60*fs))
% plot(rsp_rate(10*60*fs:20*60*fs))
% corr(yh((10*60*fs:20*60*fs)),rsp_rate((10*60*fs:20*60*fs))')
% 
% figure
% hold on
% plot(yh)
% plot(rsp_rate)


function r = dot_detrend(S,r)

r = detrend(r, S.order);  % Demean / detrend to reduce edge effects

function r = dot_outlier(S,r)

mpulse      = mean(r);
stdpulse    = 1.4826 * mad(r, 1);  % Robust to outliers: https://en.wikipedia.org/wiki/Robust_measures_of_scale
outliers    = (r > (mpulse + (S.zthresh * stdpulse)));
outliers    = outliers | (r < (mpulse - (S.zthresh * stdpulse)));
r(outliers) = nan;
r           = fillmissing(r,'makima');

function r = dot_despike(S,r,rt)

mad_thresh      = 3.0;  % Again, relatively high so only get large spikes (low-pass filter gets the rest)
n_pad           = ceil(0.25 / rt);  % 0.5 s total window length
rpulset_padded  = padarray(r, n_pad, 'symmetric');
medians         = movmedian(rpulset_padded, 2 * n_pad + 1, 'Endpoints', 'discard');
mads            = movmad(rpulset_padded, 2 * n_pad + 1, 'Endpoints', 'discard');
outliers        = (abs(r - medians) > mad_thresh * mads);
r(outliers)     = medians(outliers);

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


