function D = dot_preproc_respire_metrics_respphase(S)

% Welcome
%--------------------------------------------------------------------------
dot_banner('progress',mfilename)

% Load Data
%--------------------------------------------------------------------------
D           = dot_load(S);
[Y,folds]   = dot_struct_unflat(D.Y,'chlabel');

% Get respiration times
%--------------------------------------------------------------------------
load(S.rtimes)  

% Calculate RP
%--------------------------------------------------------------------------
r           = rtimes.rf;
t           = rtimes.time;
rt          = t(2) - t(1);
resp_max    = inf;

% Check input
assert(all(abs(r) ~= inf),'Infinity values in the respiratory regressor');
assert(~any(isnan(r)), 'Nan values in the respiratory regressors');

% Compute normalized signal and the sign of the derivative
overshoot       = find(abs(r) > resp_max);
r(overshoot)    = resp_max;
maxr            = max(r);
minr            = min(r);
npulse          = (r-minr)/(maxr-minr);

% Calculate derivative of normalised pulse wrt time over 1 sec of data as described in Glover et al.
ksize               = round(0.5 * (1/rt));
kernel              = ksize:-1:-ksize; 
kernel              = kernel ./ sum(kernel.^2);
dr                  = tapas_physio_conv(r, kernel, 'symmetric');
dr(abs(dr) < 1e-4)  = 0;
dr                  = sign(dr);

% number of histogram bins determined by dynamic range of detected values
% and length of input time course
nbins               = min(length(unique(r)), floor(length(r)/100));
[h, rout]           = hist(npulse(dr ~=0 & npulse < resp_max), nbins);
binnum              = floor(npulse*(nbins-1)) + 1;
binnum(overshoot)   = nbins;
cumsumh             = cumsum(h');
sumh                = cumsumh(end);
dr(dr == 0)         = nan;
rp                  = pi*(cumsumh(binnum)/sumh).*dr+pi;

% Store
%--------------------------------------------------------------------------
n             = numel(Y)+1;
Y(n).y        = rp(:);
Y(n).time     = t;
Y(n).modality = 'phys';
Y(n).chlabel  = S.label;
Y(n).chtype   = 'resp';
Y(n).chnum    = n;
Y(n).chbad    = false;
Y(n).chdist   = {[]};
Y(n).chloc    = nan(3,1);
Y(n).units    = 'rad';
Y(n).custom   = {''};

Y             = dot_struct_flat(Y);
D.Y           = Y;

% Save
%--------------------------------------------------------------------------
stack = dbstack;
if ~any(strcmp(extractfield(stack,'file'),'dot_preproc_respire_metrics.m'))
    D = dot_save(D,S,'r');
end
