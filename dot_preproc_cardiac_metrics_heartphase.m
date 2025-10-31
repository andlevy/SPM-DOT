function D = dot_preproc_cardiac_metrics_heartphase(S)

% Welcome
%--------------------------------------------------------------------------
dot_banner('progress',mfilename)

% Load Data
%--------------------------------------------------------------------------
D           = dot_load(S);
[Y,folds]   = dot_struct_unflat(D.Y,'chlabel');

% Get R times
%--------------------------------------------------------------------------
load(S.ctimes)  

% Calculate HR phase
%--------------------------------------------------------------------------
t           = ctimes.time;
pulset      = [nan; ctimes.rtimes; nan];
pulset      = fillmissing(pulset,'linear');
tpriorpulse = zeros(1,length(t));
tafterpulse = tpriorpulse;
for i=1:length(t)
    % check for prior heartbeat
    n = find(pulset < t(i), 1, 'last');
    if ~isempty(n) && n+1 <= length(pulset)
        tpriorpulse(i) = pulset(n);
        tafterpulse(i) = pulset(n+1);
    end
end

% Calculate cardiac phase at each slice (from Glover et al, 2000).
hrp = (2*pi*(t'-tpriorpulse)./(tafterpulse-tpriorpulse));

% Store
%--------------------------------------------------------------------------
n             = numel(Y)+1;
rt            = ctimes.time(2) - ctimes.time(1);
Y(n).y        = hrp(:);
Y(n).time     = ctimes.time;
Y(n).modality = 'phys';
Y(n).chlabel  = S.label;
Y(n).chtype   = 'cardio';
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
if ~any(strcmp(extractfield(stack,'file'),'dot_preproc_cardiac_metrics.m'))
    D = dot_save(D,S,'h');
end
