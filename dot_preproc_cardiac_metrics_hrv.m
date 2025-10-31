function D = dot_preproc_cardiacmetrics_hrv(S)

% Welcome
%--------------------------------------------------------------------------
dot_banner('progress',mfilename)

% Load Data
%--------------------------------------------------------------------------
D           = dot_load(S);
[Y,folds]   = dot_struct_unflat(D.Y,'chlabel');

% Get R times
%--------------------------------------------------------------------------
load(S.rtimes)  

% Calculate HRV
%--------------------------------------------------------------------------
error([mfilename ' still in progress'])

% Store
%--------------------------------------------------------------------------
n             = numel(Y)+1;
rt            = rtimes.time(2) - rtimes.time(1);
Y(n).y        = hrv(:);
Y(n).time     = rtimes.time;
Y(n).modality = 'phys';
Y(n).chlabel  = S.label;
Y(n).chtype   = 'cardio';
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
if ~any(strcmp(extractfield(stack,'file'),'dot_preproc_cardiac_metrics.m'))
    D = dot_save(D,S,'h');
end
