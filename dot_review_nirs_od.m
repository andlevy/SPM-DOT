function [D,figs] = dot_review_nirs_od(S)

% Load up data
%--------------------------------------------------------------------------
D = dot_load(S);


% Check data is suitable
%--------------------------------------------------------------------------
if ~strcmpi(D.nirs.mode,'od')
    error([mfilename ' is only suitable for optical density data'])
end

nchannels = D.nirs.nchannels;
nlambda   = D.nirs.nlambda;

Y         = D.Y;
[Y,mod]   = dot_struct_unflat(Y,'modality');
imod      = find(strcmp(mod,'nirs'));
t         = Y(imod).time;
y         = Y(imod).y;
units     = Y(imod).units;

k     = 1;
Chnum = 1;
figs  = {};
while k<= nchannels*nlambda

    figs{end+1} = figure('Units','normalized','Position',[.1 .1 .8 .8]);
    title('Optical Density');
    idx=1;

    for i=k:nlambda:48+k-1
        if i<=nchannels*nlambda
            subplot(4,4,idx)
            hold on
            plot(t,y(:,i),'r')
            plot(t,y(:,i+1),'b')
            plot(t,y(:,i+2),'m')
            xlabel('Time (s)')
            ylabel(units{i})
            xlim([t(1) t(end)])
            title(['Ch. ' num2str(Chnum)])
            idx=idx+1;
            Chnum=Chnum+1;
            legend(num2str(D.nirs.SD.Lambda(1)),num2str(D.nirs.SD.Lambda(2)),num2str(D.nirs.SD.Lambda(3)))
        else % k=Data.nCh+1;
        end
    end
    set(gcf,'color','w')
    sgtitle(['Subject:' D.SubID])
    drawnow
    k=k+48;
end
