function fig = dot_glm_results_brain(xSPM, ax_left, ax_right)


% brain                   = gifti(fullfile(dot_paths('dir'),'brainmesh','gm.surf.gii') );
brain                   = gifti(fullfile(dot_paths('dir'),'brainmesh','pial.surf.gii') );
[SPM,xSPM]              = spm_getSPM(xSPM);

scalp                   = gifti(SPM.xVol.G );
mask                    = SPM.VM.private.cdata(:);
Svals                   = xSPM.Vspm.private.cdata(:);
Bvals                   = dot_mesh_mapping(scalp,brain, Svals);
Bvals(Bvals==0)         = nan;
STAT                    = upper(xSPM.STAT);   % 'T' or 'F'
thr                     = xSPM.u;

Bvals(Bvals<xSPM.u)     = nan;
% mask                    = mask == 1 & Bvals >= 0;
cmap_mode               = 'one-sided';

if ~isempty(Bvals)
    lim             = [min(Bvals(isfinite(Bvals))), max(Bvals(isfinite(Bvals)))];
    if lim(1) == lim(2)
        lim(1) = lim(1).*.97;
        lim(2) = lim(2).*1.03;
    end

    [cmap, idx_thr] = dot_glm_results_cmap(cmap_mode, thr, lim, 256);
end

% fig = figure('Color','w','Units','centimeters','Position',[2,2,30,15]);
% subplot(1,2,1)
axes(ax_left);
hold on
dot_plot_mesh(brain,'brain','view','right')
dot_plot_mesh(brain,Bvals,'view','right')
camlight

colormap(ax_left,cmap)
% clim(lim);

% subplot(1,2,2)

axes(ax_right);
hold on
dot_plot_mesh(brain,'brain','view','left')
dot_plot_mesh(brain,Bvals,'view','left')
camlight
% clim(lim);

colormap(ax_right,cmap)

cb          = colorbar(ax_left);
cb.Position = [0.48,0.05,.02,.24];

% % Save
% %--------------------------------------------------------------------------
% savedir  = fullfile(xSPM.swd,'report');
% if ~exist(savedir,'dir')
%     mkdir(savedir)
% end
% savepath = fullfile(savedir,[xSPM.title '_brain']);
% exportgraphics(fig,[savepath '.pdf'],'ContentType','vector');          % PDF, no margins
% exportgraphics(fig,[savepath '.png'],'Resolution',300,'BackgroundColor','white');  % PNG
