function [yp,tp] = dot_preproc(S,y,t)

% Preprocess data
%--------------------------------------------------------------------------
yp = y;
tp = t;
rt = tp(2)-tp(1);
fs = 1/rt;

for p = 1:numel(S.preproc)
    process = char(fieldnames(S.preproc{p}));

    switch process

        case 'resample'

            F       = S.preproc{p}.resample;
            [yp,tp] = dot_resample(F,yp,tp);
            rt      = tp(2)-tp(1);
            fs      = 1/rt;

        case 'filter'

            F  = S.preproc{p}.filter;
            yp = dot_filter(F, yp', fs)';

        case 'normalise'

            yp = yp/max(abs(yp));

        case 'rescale'

            yp = rescale(yp,S.preproc{p}.rescale.range(1),S.preproc{p}.rescale.range(2));

        case 'detrend'

            F  = S.preproc{p}.detrend;
            yp = dot_detrend(F,yp);

        case 'despike'

            F  = S.preproc{p}.despike;
            yp = dot_despike(F,yp,rt);

        case 'movmean'

            yp = movmean(yp,fs*S.preproc{p}.movmean.window);

        case 'movzscore'

            window_size = S.preproc{p}.movzscore.window *fs;
            mov_mean = movmean(yp, window_size, 'Endpoints', 'shrink');
            mov_std  = movstd(yp, window_size, 'Endpoints', 'shrink');
            mov_std(mov_std == 0) = 1;
            yp      = (yp - mov_mean) ./ mov_std;

        case 'outlier'

            F  = S.preproc{p}.outlier;
            yp = dot_outlier(F,yp);

        case 'smooth'

            yp = smoothdata(yp,S.preproc{p}.smooth.method,S.preproc{p}.smooth.window*fs);
       
        case 'hampel'

            [yp, outliers] = hampel(yp,fs*S.preproc{p}.hampel.window,S.preproc{p}.hampel.sigma);
       
        otherwise
            
            error('Requested process not recognised')

    end
end

function [r,tr] = dot_resample(S,r,t)

fs              = 1./(t(2)-t(1));
nsamples        = size(r,1);
P               = round(100*S.fsample_new)/100;
Q               = round(100*fs)/100;
tr              = ft_preproc_resample(t, Q, P,S.method);
nsamples_new    = length(tr);
fsample_new     = (nsamples_new/nsamples)*fs;

if abs(S.fsample_new - fsample_new)<=0.01
    fsample_new = S.fsample_new;
else
    fsample_new = round(100*fsample_new)/100;
end
r               = ft_preproc_resample(r', Q, P, S.method)';
tr              = (0:(size(r,1)-1))*1./fsample_new;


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


