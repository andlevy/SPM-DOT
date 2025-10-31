function [D1,figs] = dot_review_nirs_filter(S)


% Get pre data
%--------------------------------------------------------------
T       = [];
T.D     = S.D0;
D0      = dot_load(T);
Y0      = D0.Y;
t0      = Y0.time;
y0      = dot_getdata(Y0,'modality','nirs');

% Get post data
%--------------------------------------------------------------
T       = [];
T.D     = S.D1;
D1      = dot_load(T);
Y1      = D1.Y;
t1      = Y1.time;
y1      = dot_getdata(Y1,'modality','nirs');

k     = 1;
Chnum = 1;
figs  = {};

switch D1.nirs.mode
    case {'od','intensity'}
        n = D1.nirs.nlambda;
    case 'conc'
        n = D1.nirs.nchromo;
end

while k<=D1.nirs.nchannels*n
    figs{end+1} = figure('Units','normalized','Position',[.1 .1 .8 .8]);
    title('Band pass');
    idx=1;
    for i=k:3:48+k-1
        if i<=D1.nirs.nchannels*n
            subplot(4,4,idx)
            hold on
            plot(t0,y0(:,i),'k')
            plot(t1,y1(:,i),'r')
            xlabel('Time (s)')
            ylabel('OD (a.u.)')
            xlim([t0(1) t0(end)])
            title(['Ch. ' num2str(Chnum)])
            legend('unfiltered','filtered')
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