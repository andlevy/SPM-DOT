function [D,figs]  = dot_review_nirs_conc(S)


% Load up data
%--------------------------------------------------------------------------
D       = dot_load(S);
[Y,mod] = dot_struct_unflat(D.Y,{'modality','chtype'});
ihbo    = find(contains(mod,'hbo','IgnoreCase',true));
ihbr    = find(contains(mod,'hbr','IgnoreCase',true));
ihbt    = find(contains(mod,'hbt','IgnoreCase',true));
icbsi    = find(contains(mod,'cbsi','IgnoreCase',true));

ichrom = [ihbo ihbr ihbt icbsi];
% Check data is suitable
%--------------------------------------------------------------------------
if ~strcmpi(D.nirs.mode,'conc')
    error([mfilename ' is only suitable for concentration data'])
end

nchannels   = D.nirs.nchannels;
nchromo     = D.nirs.nchromo;
chromlabels = D.nirs.chromlabels;
t           = Y(ihbo).time;
% y           = Y(imod).y;

% map line colours to chromo order
%--------------------------------------------------------------------------
% order = {'hbo','hbr','hbt','cbsi'};
% cols  = {'r','b','k','g'};
% lower(chromlabels)


chromorder = {'hbo','hbr','hbt','cbsi'};
cols  = {'r','b','k','g'};

% Reorder cols based on chromlabels
[~, idx] = ismember(lower(chromlabels), chromorder);

% Check for errors
if any(idx == 0)
    error('Error: chromlabels contains a string not in chromorder.');
end

cols = cols(idx);


k=1;
Chnum=1;
figs = {};
while k<=nchannels

    figs{end+1} = figure('Units','normalized','Position',[.1 .1 .8 .8]);
    title('Hemodynamic conc changes');
    idx=1;

    for i=k:16+k-1
        if i<=nchannels

            subplot(4,4,idx)
            hold on
            for j = 1:nchromo
                plot(t,Y(ichrom(j)).y(:,i),cols{j})
            end

            % plot(t,Data.HbR(:,i),'b')

            xlabel('Time (s)')
            ylabel('HemoConcChanges (\muMol/l)')
            xlim([t(1) t(end)])
            title(['Ch. ' num2str(Chnum)])
            legend(chromlabels)
            idx=idx+1;
            Chnum=Chnum+1;

        else % k=Data.nCh+1;
        end
    end
    set(gcf,'color','w')
    sgtitle(['Subject:' D.SubID])
    drawnow
    k=k+16;
end


