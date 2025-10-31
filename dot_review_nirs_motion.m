function [D1,figs] = dot_review_nirs_motion(S)


% Get pre data
%--------------------------------------------------------------
T           = [];
T.D         = S.D0;
D0          = dot_load(T);
Y0          = D0.Y;
[Y0,mod0]   = dot_struct_unflat(Y0,'modality');
imod0       = find(strcmp(mod0,'nirs'));
y0          = Y0(imod0).y;
t0          = Y0(imod0).time;
units0      = Y0(imod0).units;

% Get post data
%--------------------------------------------------------------
T           = [];
T.D         = S.D1;
D1          = dot_load(T);
Y1          = D1.Y;
[Y1,mod1]   = dot_struct_unflat(Y1,'modality');
imod1       = find(strcmp(mod1,'nirs'));
y1          = Y1(imod1).y;
t1          = Y1(imod1).time;
units1      = Y1(imod1).units;

k     = 1;
Chnum = 1;
figs  = {};

switch D1.nirs.mode
    case {'od','intensity'}
        n = D1.nirs.nlambda;
    case 'conc'
        n = D1.nirs.nchromo;
end

while k <= D1.nirs.nchannels*n

    figs{end+1} = figure('Units','normalized','Position',[.1 .1 .8 .8]);
    title('Motion Correction');
    idx = 1;

    for i=k:3:48+k-1
        if i<=D1.nirs.nchannels*n

            subplot(4,4,idx)
            hold on

            plot(t0,y0(:,i),'k')
            plot(t1,y1(:,i),'r')

            xlabel('Time (s)')
            ylabel(units1{i})
            xlim([t1(1) t1(end)])
            title(['Ch. ' num2str(Chnum)])
            legend('Raw','MA corrected')
            idx=idx+1;
            Chnum=Chnum+1;
        else % k=Data.nCh+1;
        end
    end

    set(gcf,'color','w')
    sgtitle(['Subject:' D1.SubID])
    drawnow

    k=k+48;
end