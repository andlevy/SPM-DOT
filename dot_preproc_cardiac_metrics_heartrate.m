function D = dot_preproc_cardiac_metrics_heartrate(S)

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

% Calculate HR
%--------------------------------------------------------------------------
r       = [nan; ctimes.rtimes];
r       = fillmissing(r,'linear');
t       = ctimes.time;
% hrd     = 1./diff(ctimes.rtimes)*60;
% hrtime  = ctimes.rtimes(2:end);

n       = length(t);
sws     = S.window_length; % sliding window width

hr = zeros(size(t));
for i = 1:n
    switch S.window_type
        case 'symmetric'
            iL = find(r > t(i) - sws/2,1,'first') - 1;   % -1 to compute heart rate at all beats within the sliding window
            iR = find(r < t(i) + sws/2, 1, 'last') + 1;
            % iR = find(r < t(i), 1, 'last') + 1;
        case 'causal'
            iL = find(r > t(i) - sws,1,'first') - 1;   % -1 to compute heart rate at all beats within the sliding window
            iR = find(r < t(i), 1, 'last') + 1;
    end

   iL = max(1, iL);
   iR = min(iR, length(r));
   if ~isempty(iL) && ~isempty(iR)
    hr(i) = 1./mean(diff(r(iL:iR)))*60;
   end
end

%{
figure;
hold on
plot(HR)
plot(hr)
% plot(hri)
%}

% % Interpolate
% %--------------------------------------------------------------------------
% hri     = interp1(hrtime,hrd,rtimes.time,'linear');
% hri     = fillmissing(hri,'linear');

% Store
%--------------------------------------------------------------------------
n             = numel(Y)+1;
rt            = ctimes.time(2) - ctimes.time(1);
Y(n).y        = hr(:);
Y(n).time     = ctimes.time;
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

