function dot_glm_results_report(GDir)

S                   = [];
S.G.path            = fullfile(GDir,'3_GLM_TD');
S.G.expr            = '^groupdot.mat';



% S.report(1).chrom   = 'cbsi';
% S.report(1).effect  = 'main effect sensory';

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    G               = genscript(S);
    return
end

dot_banner('progress',mfilename)

% Load up subject-level data
%--------------------------------------------------------------------------
D       = dot_load(S.G);

% Load and create grand optode figure
%----------------------------------------------------------------------
optodes    = D.modalityinfo.nirs.optodes_reg;
brain      = gifti(fullfile(dot_paths('dir'),'brainmesh','pial.surf.gii') );
scalp      = gifti(fullfile(spm('dir'),'canonical','scalp_2562.surf.gii'));
maskpths   = cellstr(spm_select('FPListRec',S.G.path,'mask.gii' ));

for m = 1:numel(maskpths)
    if m == 1
        mask = gifti(maskpths{m}).cdata(:);
    else
        mask = mask + gifti(maskpths{m}).cdata(:);
    end
end
mask     = mask./numel(maskpths);
mask(mask==0) = nan;
fig      = figure('Color','w','Units','centimeters','Position',[5 5 20 14]);
p_scalp  = dot_plot_mesh(brain,'brain','view','top');
p_scalp  = dot_plot_mesh(scalp,'scalp','view','top','facealpha',.2);
p_scalp  = dot_plot_mesh(scalp,mask,'view','top','facealpha',.8);
% dot_plot_optodes(scalp,optodes,'all');


thresholds = {.05,'FWE';.001,'none';.05,'none'};
chrom      = fieldnames(D.glm.spm);
% Create chromophore name mapping
chromNames = struct('cbsi', 'CBSI', ...
                    'hbo', 'Oxyhemoglobin', ...
                    'hbr', 'Deoxyhemoglobin');
% Initialize report path
reportPath = fullfile(S.G.path, 'GLM_Report.pdf');

% Delete old report if it exists
if exist(reportPath, 'file')
    delete(reportPath);
end

for iC = 1:numel(chrom)

      
    
    % Create chromophore separator page
    %----------------------------------------------------------------------
    figChromPage = figure('Units','centimeters','Position',[0 0 21 29.7]);
    figChromPage.Color = 'w';
    
    % Get chromophore display name
    chromName = chrom{iC};
    if isfield(chromNames, lower(chromName))
        displayName = chromNames.(lower(chromName));
    else
        displayName = upper(chromName);
    end
    
    % Add large centered title
    annotation('textbox', [0.1 0.4 0.8 0.2], ...
        'String', displayName, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', ...
        'FontSize', 48, ...
        'FontWeight', 'bold', ...
        'LineStyle', 'none');
    
    % Append chromophore page to PDF
    exportgraphics(figChromPage, reportPath, 'Append', true, ...
        'ContentType', 'image', 'BackgroundColor', 'white');
    
    close(figChromPage)

    
    glms = D.glm.spm.(chrom{iC});


    for iG = 1:numel(glms)

        load(glms{iG},'SPM')

        xCon = SPM.xCon;

        for iCon = 1:numel(xCon)

            % Establish threshold
            %--------------------------------------------------------------
            iThresh = 0;
            for iT = 1:size(thresholds,1)

                xSPM            = struct();
                xSPM.swd        = SPM.swd;
                xSPM.Ic         = iCon;
                xSPM.n          = 1;
                xSPM.thresDesc  = thresholds{iT,2};%'FWE';
                xSPM.u          = thresholds{iT,1};
                xSPM.k          = 0;
                xSPM.Im         = [];
                [~,xSPM]        = spm_getSPM(xSPM);

                if ~isempty(xSPM.Z)
                    iThresh = iT;
                    break
                end
            end


            % Intialise new page figure
            %--------------------------------------------------------------
            figpage = figure('Units','centimeters','Position',[0 0 21 29.7]);
            figpage.Color = 'w';

            % Add title
            %----------
            sgtitle(xSPM.title)
            if iThresh > 0

                xThresh = min(iThresh+1,3);
                % Report classical inference
                %==========================================================
                fSPM            = struct();
                fSPM.swd        = SPM.swd;
                fSPM.Ic         = iCon;
                fSPM.n          = 1;
                fSPM.thresDesc  = 'none';%thresholds{xThresh,2};
                fSPM.u          = .05;
                fSPM.k          = 0;
                fSPM.Im         = [];

                tSPM            = struct();
                tSPM.swd        = SPM.swd;
                tSPM.Ic         = iCon;
                tSPM.n          = 1;
                tSPM.thresDesc  = thresholds{iThresh,2};
                tSPM.u          = thresholds{iThresh,1};
                tSPM.k          = 0;
                tSPM.Im         = [];

                % Create axes for layout
                %----------------------------------------------------------
                ax_scalp_L = subplot('Position', [0.05 0.65 0.4 0.28]);
                ax_scalp_R = subplot('Position', [0.55 0.65 0.4 0.28]);
                ax_table   = subplot('Position', [0.1 0.38 0.8 0.2]);
                ax_brain_L = subplot('Position', [0.05 0.05 0.4 0.28]);
                ax_brain_R = subplot('Position', [0.55 0.05 0.4 0.28]);

                % Create scalp topological map
                %----------------------------------------------------------
                % figscalp = dot_glm_results_scalp(xSPM,optodes);
                dot_glm_results_scalp(fSPM, optodes, ax_scalp_L, ax_scalp_R);

                % Add threshold annotation below scalp images
                %----------------------------------------------------------
                threshStr = sprintf('P < %.3f', thresholds{iThresh,1});
                if strcmpi(thresholds{iThresh,2}, 'FWE')
                    threshStr = [threshStr ' (FWE corrected)'];
                elseif strcmpi(thresholds{iThresh,2}, 'none')
                    threshStr = [threshStr ' (uncorrected)'];
                end

                annotation('textbox', [0.05 0.60 0.9 0.03], ...
                    'String', threshStr, ...
                    'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'middle', ...
                    'FontSize', 12, ...
                    'FontWeight', 'bold', ...
                    'LineStyle', 'none');

                % Create printable statistics table
                %----------------------------------------------------------
                dot_glm_results_summarytable(tSPM,ax_table );

                % Create brain projection topological map
                %----------------------------------------------------------
                dot_glm_results_brain(fSPM,ax_brain_L,ax_brain_R);

                % Create effects plot at maxima
                %----------------------------------------------------------
                % figbrain = dot_glm_results_effect(xSPM);


            else

                % Report default Bayes diagnostic inference
                %==========================================================


            end

            % Append this page to PDF
            exportgraphics(figpage, reportPath, 'Append', true, ...
                'ContentType', 'image', 'BackgroundColor', 'white');


            close(figpage)

        end
    end
end



