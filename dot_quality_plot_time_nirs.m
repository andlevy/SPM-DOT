function dot_quality_plot_time_nirs(ax,t,y,units,chnum,legs,bad,events)

hold(ax,'on')

% Underlay Stimulation Blocks
%--------------------------------------------------------------------------
if istable(events)
    events = table2struct(events);
end

cols = {'r','b','g','y'};
for i = 1:numel(events.EventName)
    for j = 1:length(events.Onsets{i})

        stimStart   = events.Onsets{i}(j);
        stimEnd     = stimStart + events.Durations{i}(j);
        xPatch      = [stimStart stimEnd stimEnd stimStart];
        yPatch      = [min(y(:)) min(y(:)) max(y(:)) max(y(:))];

        if ~bad
            fill(ax,xPatch, yPatch, cols{i}, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
        else
            fill(ax,xPatch, yPatch, [.5 .5 .5], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
        end

    end
end



if ~bad
    plot(ax,t,y)
else
    plot(ax,t,y,'Color',[.5 .5 .5])
end




xlabel(ax,'Time (s)')
ylabel(ax,units)
title(ax,['Ch. ' num2str(chnum)])
legend(ax,legs)
axis(ax,'tight')

hold(ax,'off')