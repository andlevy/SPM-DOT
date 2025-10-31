function [D,figs] = dot_review_nirs_raw(S)


% Load up data
%--------------------------------------------------------------------------
D           = dot_load(S);
Y           = D.Y;
[Y,mod]     = dot_struct_unflat(Y,'modality');
imod        = find(strcmp(mod,'nirs'));

% Check data is suitable
%--------------------------------------------------------------------------
if ~strcmpi(D.nirs.mode,'intensity')
    error([mfilename ' is only suitable for intensity data'])
end

% Get variables
%--------------------------------------------------------------------------
nchannels = D.nirs.nchannels;
nlambda   = D.nirs.nlambda;
t         = Y(imod).time;
fs        = Y(imod).fs;
y         = Y(imod).y;
units     = Y(imod).units;


% Time
%--------------------------------------------------------------------------
k     = 1;
Chnum = 1;
figs  = {};

while k<= nchannels*nlambda 

    figs{end+1} = figure('Units','normalized','Position',[.1 .1 .8 .8]);
    title('Intensity');
    idx=1;
    for i=k:nlambda:48+k-1
        if i<= nchannels*nlambda

            subplot(4,4,idx)
            plot(t,y(:,i),'r')
            hold on
            plot(t,y(:,i+1),'b')
            plot(t,y(:,i+2),'m')
            xlabel('Time (s)')
            ylabel(units{i})
            xlim([t(1) t(end)])
            title(['Ch. ' num2str(Chnum)])
            legend(num2str(D.nirs.SD.Lambda(1)),num2str(D.nirs.SD.Lambda(2)),num2str(D.nirs.SD.Lambda(3)))

            idx=idx+1;
            Chnum=Chnum+1;

        else % k=Data.nCh+1;
        end
    end
    set(gcf,'color','w')
    sgtitle(['Subject:' D.SubID])
    drawnow
    k=k+48;


end

% Raw Intensity PSD visualization
%--------------------------------------------------------------------------
k=1;
Chnum=1;
while k<= nchannels*nlambda 

    figs{end+1} = figure('Units','normalized','Position',[.1 .1 .8 .8]);
    title('PSD');
    idx=1;

    for i=k:nlambda:48+k-1
        if i<= nchannels*nlambda 
            subplot(4,4,idx)
            hold on
            [pxx,f] = pwelch(y(:,i),round(100*fs),[],[],fs);
            plot(f,20*log10(pxx),'r')
            [pxx,f] = pwelch(y(:,i+1),round(100*fs),[],[],fs);
            plot(f,20*log10(pxx),'b')
            [pxx,f] = pwelch(y(:,i+2),round(100*fs),[],[],fs);
            plot(f,20*log10(pxx),'m')
            xlabel('Frequency (Hz)')
            ylabel('PSD (dB/Hz)')
            xlim([f(1) f(end)])
            title(['Ch. ' num2str(Chnum)])
            legend(num2str(D.nirs.SD.Lambda(1)),num2str(D.nirs.SD.Lambda(2)),num2str(D.nirs.SD.Lambda(3)))
            idx=idx+1;
            Chnum=Chnum+1;
        else % k=Data.nCh+1;
        end
    end

    set(gcf,'color','w')
    sgtitle(['Subject:' D.SubID])
    drawnow
    k=k+48;
end

