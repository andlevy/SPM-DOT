function dot_quality_plot_freq_nirs(ax,modlaity,t,y,units,chnum,legs,bad,events)

hold(ax,'on')
fs      = 1./mean(diff(t));
[pxx,f] = pwelch(y,round(100*fs),[],[],fs);
if ~bad
    plot(ax,f,20*log10(pxx))
else
    plot(ax,f,20*log10(pxx),'Color',[.5 .5 .5])
end


% % Overlay Stimulation Spectral Power
% %--------------------------------------------------------------------------
% boxcar_signal   = zeros(size(t));
% events          = table2struct(events);
% 
% for i = 1:numel(events)
%     for j = 1:length(events(i).Onsets)
% 
%         onset_idx  = find(t >= events(i).Onsets(j), 1);
%         offset_idx = find(t >= (events(i).Onsets(j) + events(i).Durations(j)), 1);
% 
%         if ~isempty(onset_idx) && ~isempty(offset_idx)
%             boxcar_signal(onset_idx:offset_idx) = 1; % Set boxcar event to 1
%         end
% 
%     end
% end
% 
% % Compute PSD of the Boxcar Signal
% %--------------------------------------------------------------------------
% [pxx_boxcar, f_boxcar]  = pwelch(boxcar_signal, round(100*fs), [], [], fs);
% pxx_boxcar              = pxx_boxcar / max(pxx_boxcar) * max(pxx); 
% 
% if ~bad
%     fill(ax, [f_boxcar; flipud(f_boxcar)], [20*log10(pxx_boxcar); ones(size(pxx_boxcar)).*min(20*log10(pxx))], ...
%         'r', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
% else
%     fill(ax, [f_boxcar; flipud(f_boxcar)], [20*log10(pxx_boxcar); ones(size(pxx_boxcar)).*min(20*log10(pxx))], ...
%         [.5 .5 .5], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
% end

xlabel(ax,'Frequency (Hz)')
ylabel(ax,'PSD (dB/Hz)')
xlim(ax,[f(1) f(end)])
ylim(ax,[min(20*log10(pxx(:))) max(20*log10(pxx(:)))])
legend(ax,legs)
title(ax,['Ch. ' num2str(chnum)])

hold(ax,'off')