function dot_glm_results_scalp(xSPM, optodes, ax_left, ax_right)


[SPM,xSPM]      = spm_getSPM(xSPM);

g               = gifti(SPM.xVol.G );
mask            = SPM.VM.private.cdata(:);
Tvals           = xSPM.Vspm.private.cdata(:);

% Thresholding depends on statistic type
STAT = upper(xSPM.STAT);   % 'T' or 'F'
thr  = xSPM.u;

switch STAT
    case 'T'
        % Option: one-sided (default) or two-sided
        two_sided = false;   % <-- flip this if you want one-sided
        if two_sided
            mask = mask == 1 & abs(Tvals) >= thr;
            cmap_mode = 'two-sided';
        else
            mask = mask == 1 & Tvals >= 0;
            cmap_mode = 'one-sided';
        end

    case 'F'
        % F stats are always one-sided (non-negative)
        mask = mask == 1 & Tvals >= 0;
        cmap_mode = 'one-sided';
end

Tvals(mask==0)  = nan;
lim             = [min(Tvals(isfinite(Tvals))), max(Tvals(isfinite(Tvals)))];
[cmap, idx_thr] = dot_glm_results_cmap(cmap_mode, thr, lim, 256);

% fig      = figure('Color','w','Units','centimeters','Position',[2,2,30,15]);

% subplot(1,2,1)
axes(ax_left);
hold on
p_scalp         = dot_plot_mesh(g,'scalp','view','right');
p_vals          = dot_plot_mesh(g,Tvals,'view','right');
dot_plot_optodes(g,optodes,'channels','facealpha',.33);
clim(ax_left,lim);
colormap(ax_left,cmap);

% subplot(1,2,2)

axes(ax_right);
hold on
p_scalp         = dot_plot_mesh(g,'scalp','view','left');
p_vals          = dot_plot_mesh(g,Tvals,'view','left');
dot_plot_optodes(g,optodes,'channels','facealpha',.33);
colormap(ax_right,cmap);
clim(ax_right,lim);
cb          = colorbar(ax_right);
cb.Position = [.48,.68,.03,.22];

% 
% % Save
% %--------------------------------------------------------------------------
% savedir  = fullfile(xSPM.swd,'report');
% if ~exist(savedir,'dir')
%     mkdir(savedir)
% end
% savepath = fullfile(savedir,[xSPM.title '_scalp']);
% exportgraphics(fig,[savepath '.pdf'],'ContentType','vector');          % PDF, no margins
% exportgraphics(fig,[savepath '.png'],'Resolution',300,'BackgroundColor','white');  % PNG
% 

