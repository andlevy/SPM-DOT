function TabDat = dot_glm_results_summarytable(xSPM, ax_target)
% Modified to accept target axes for plotting table
% If ax_target not provided, creates standalone figure (backward compatible)

% Get table of results
%--------------------------------------------------------------------------
spm('ChMod','fmri')
[hReg, xSPM, SPM] = spm_results_ui('Setup', xSPM);
TabDat = spm_list('table', xSPM);
spm_list('display', TabDat, []);

% Extract table information
%--------------------------------------------------------------------------
hAx = findall(0,'Type','axes','Tag','SPMList');
assert(~isempty(hAx), 'SPMList axes not found.');
hAx = hAx(1);

% Determine if we're using provided axes or creating new figure
%--------------------------------------------------------------------------
if nargin < 2 || isempty(ax_target)
    % Create standalone figure (original behavior)
    tmpFig = figure( ...
        'Color','w', ...
        'Visible','on', ...
        'Units','centimeters',...
        'Position',[1 1 21 12]);
    newAx = copyobj(hAx, tmpFig);
    set(newAx,'Units','normalized','Position',[.03 0 .93 .97]);
    standalone = true;
else
    % Use provided axes
    parentFig = ax_target.Parent;
    newAx = copyobj(hAx, parentFig);
    
    % Match the position and properties of target axes
    newAx.Units = ax_target.Units;
    newAx.Position = ax_target.Position;
    
    % Delete the placeholder axes
    delete(ax_target);
    
    standalone = false;
end

axis(newAx,'off'); 
drawnow;

% Include footer information
%--------------------------------------------------------------------------
allTxt = findall(newAx, 'Type','text');
allLin = findall(newAx, 'Type','line');
yMin = 0; yMax = 0;

if ~isempty(allTxt)
    yPos = cell2mat(get(allTxt, 'Position')); % Nx3
    yMin = min(yPos(:,2));
    yMax = max(yPos(:,2));
end

if ~isempty(allLin)
    yData = cellfun(@(v) min(v(:)), get(allLin,'YData'));
    yMin = min([yMin; yData(:)]);
    yDataMax = cellfun(@(v) max(v(:)), get(allLin,'YData'));
    yMax = max([yMax; yDataMax(:)]);
end

% % Add a small margin in the same units as the axes
% yl = get(newAx,'YLim');
% if ~isempty(yMin) && ~isempty(yMax)
%     pad = 0.01 * diff(yl); % 1 percent padding
%     set(newAx, 'YLim', [min(yMin, yl(1)) - pad, max(yMax, yl(2)) + pad]);
% end
% 
% axis(newAx,'off'); % SPM already uses invisible axes; keep clean
% set(newAx.Parent, 'InvertHardcopy','off'); % avoid background inversion
% 
% hNote = findobj(newAx, 'Type','text', 'String', TabDat.str);
% assert(~isempty(hNote), 'Could not locate filtering note text');
% y_note = hNote(1).Position(2);
% 
% % Collect all text Y positions
% txt = findall(newAx,'Type','text');
% yAll = cell2mat(get(txt,'Position')); % Nx3
% yAll = yAll(:,2);
% 
% % Estimate row spacing from table rows above the note
% y_rows = sort(unique(round(yAll(yAll > y_note + eps), 6)), 'descend');
% dyCand = diff(y_rows);
% dyCand = dyCand(dyCand > 0);
% 
% if isempty(dyCand)
%     dy = 10; % fallback
% else
%     dy = median(dyCand); % typical line spacing
% end
% 
% % Bottom of data region = smallest y strictly above the note
% y_bottom = min(y_rows);
% if isempty(y_bottom) || ~isfinite(y_bottom)
%     % nothing above the note, bail out
%     y_bottom = y_note + 3*dy;
% end
% 
% gap_rows = 0.35; % target gap in units of dy
% y_note_target = y_bottom - gap_rows*dy;
% delta = y_note_target - y_note;
% 
% % Translate: the note itself, all texts at or below the note,
% % the footer red line near y ≈ 0, and any lines at or below the note.
% 
% % Texts
% for k = 1:numel(txt)
%     p = get(txt(k),'Position');
%     if p(2) <= y_note + eps
%         p(2) = p(2) + delta;
%         set(txt(k),'Position',p);
%     end
% end
% 
% % Lines
% lns = findall(newAx,'Type','line');
% for k = 1:numel(lns)
%     Y = get(lns(k),'YData');
%     if any(Y <= y_note + eps) || any(Y < 0.1) % includes footer top line
%         set(lns(k),'YData', Y + delta);
%     end
% end

% delete(hNote)

% Export (only if standalone)
%--------------------------------------------------------------------------
if standalone
    savedir = fullfile(xSPM.swd,'report');
    if ~exist(savedir,'dir')
        mkdir(savedir)
    end
    savepath = fullfile(savedir,[xSPM.title '_summarytable']);
    exportgraphics(newAx,[savepath '.pdf'],'ContentType','vector');
    exportgraphics(newAx,[savepath '.png'],'Resolution',300,'BackgroundColor','white');
end

end