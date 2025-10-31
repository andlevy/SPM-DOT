function dot_quality_plot_time(ax,modality,t,y,units,chnum,legs,bad,events)


switch modality
    case 'nirs'
        dot_quality_plot_time_nirs(ax,t,y,units,chnum,legs,bad,events)
    case 'phys'
        dot_quality_plot_time_phys(ax,t,y,units,chnum,legs,bad,events)
end


% hold(ax,'on')
% 
% if ~bad
%     plot(ax,t,y)
% else
%     plot(ax,t,y,'Color',[.5 .5 .5])
% end
% 
% % Overlay Stimulation Blocks
% %--------------------------------------------------------------------------
% events = table2struct(events);
% 
% for i = 1:numel(events)
%     for j = 1:length(events(i).Onsets)
% 
%         stimStart   = events(i).Onsets(j);
%         stimEnd     = stimStart + events(i).Durations(j);
%         xPatch      = [stimStart stimEnd stimEnd stimStart];
%         yPatch      = [min(y(:)) min(y(:)) max(y(:)) max(y(:))];
% 
%         fill(ax,xPatch, yPatch, 'r', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
% 
%     end
% end
% 
% 
% 
% xlabel(ax,'Time (s)')
% ylabel(ax,units)
% title(ax,['Ch. ' num2str(chnum)])
% legend(ax,legs)
% axis(ax,'tight')
% 
% hold(ax,'off')