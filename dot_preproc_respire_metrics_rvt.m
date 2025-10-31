function D = dot_preproc_respire_metrics_rvt(S)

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

% Calculate RVT
%--------------------------------------------------------------------------
% interpolate minima an maxima...as in Birn et al., 2006
y               = rtimes.r;
t               = rtimes.time;
rt              = t(2)-t(1);
rmax            = rtimes.rmax;
rmin            = rtimes.rmin;
imax            = rtimes.imax;
imin            = rtimes.imin;
ampmax          = interp1(rmax, y(imax), t, 'linear', 'extrap');
ampmin          = interp1(rmin, y(imin), t, 'linear', 'extrap');
dur             = diff(rmin);
rr              = interp1(rmin(2:end), dur, t,'makima');
rr              = fillmissing(rr,"makima");
rv              = (ampmax - ampmin);
rvt             = rv./rr;

% Store
%--------------------------------------------------------------------------
n             = numel(Y)+1;
Y(n).y        = rvt(:);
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
