function D = dot_preproc_respmetrics_resprate(S)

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

% Calculate RR
%--------------------------------------------------------------------------
rmin            = rtimes.rmin;
dur             = diff(rmin);
t               = rtimes.time;
rr              = interp1(rmin(2:end), dur, t,'makima');
rr              = fillmissing(rr,"makima");
rr              = 1./rr*60;

% Store
%--------------------------------------------------------------------------
n             = numel(Y)+1;
rt            = t(2) - t(1);
Y(n).y        = rr(:);
Y(n).time     = t;
Y(n).modality = 'phys';
Y(n).chlabel  = S.label;
Y(n).chtype   = 'resp';
Y(n).chnum    = n;
Y(n).chbad    = false;
Y(n).chdist   = {[]};
Y(n).chloc    = nan(3,1);
Y(n).units    = 'bpm';
Y(n).custom   = {''};

Y             = dot_struct_flat(Y);
D.Y           = Y;

% Save
%--------------------------------------------------------------------------
stack = dbstack;
if ~any(strcmp(extractfield(stack,'file'),'dot_preproc_respire_metrics.m'))
    D = dot_save(D,S,'r');
end
