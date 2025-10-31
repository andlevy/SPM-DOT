function D = dot_glm_estimate(S)

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    D               = genscript(S);
    return
end

% Defaults
%--------------------------------------------------------------------------
try S.method;          catch, S.method          = 'classical';  end   % 'classical','bayesian_peb','bayesian_ar'
try S.write_residuals; catch, S.write_residuals = false;        end   % write residual images (classical only)

if settings_only
    D = gencode(S)';
    return
end

% Load D
%--------------------------------------------------------------------------
D       = dot_load(S);
chrom   = fieldnames(D.glm.spm);

for c = 1:numel(chrom)

    %-Load SPM.mat file
    %----------------------------------------------------------------------
    if ~iscell(D.glm.spm.(chrom{c}))
        D.glm.spm.(chrom{c}) = {D.glm.spm.(chrom{c})};
    end

    for e = 1:numel( D.glm.spm.(chrom{c}) )

        SPM = dot_load( D.glm.spm.(chrom{c}){e} );

        if ~exist('SPM','var')
            error('The MAT-file does not contain an SPM variable.');
        end

        %-Move to the directory where the SPM.mat file is
        %------------------------------------------------------------------
        original_dir = pwd;
        cd(SPM.swd);

        %==================================================================
        %                  R E M L   E S T I M A T I O N
        %==================================================================
        if strcmpi(S.method,'classical')

            %-ReML estimation of the model
            %--------------------------------------------------------------
            SPM = spm_spm(SPM);

            %-Automatically set up contrasts for factorial designs
            %--------------------------------------------------------------
            if isfield(SPM,'factor') && ~isempty(SPM.factor)

                Ic       = [];
                xNames   = SPM.xX.name;

                %-Generate contrasts
                %----------------------------------------------------------
                cons = dot_design_contrasts(SPM);

            
                if SPM.factor(1).levels > 1

                    % % Add any contrast
                    % %------------------------------------------------------
                    % i               = strncmp('Average',extractfield(cons,'name'),7);
                    % w               = diag(cons(i).c);
                    % cons(end+1).c   = w(~all(w==0,1),:);
                    % cons(end).name  = 'Any effect of condition';
                    % 
                    % % Add simple effects
                    % %------------------------------------------------------
                    % if numel(SPM.factor) == 2
                    %     simp   = [1 -1 0 0;0 0 1 -1;1 0 -1 0;0 1 0 -1];
                    %     % labels = {};
                    %     for s = 1:size(simp,1)
                    %         cons(end+1).c  =  simp(s,:);
                    %         cons(end).name = ['Simple effect ' num2str(s)];
                    %     end
                    % end

                    %-Create F-contrasts
                    %------------------------------------------------------
                    STAT      = 'F';
                    for i=1:length(cons)

                        con         = cons(i).c;
                        name        = cons(i).name;
                        % [~,idx]     = find(con);
                        % xnames      = xNames(idx);
                        % weights     = con(:,idx);
                        % label       = make_contrast_label(weights,xnames,STAT);
                        % name        = [name ' ' label];
                        [w,I]       = spm_conman('ParseCon',con,SPM.xX.xKXs,STAT);

                        if all(I)
                            DxCon = spm_FcUtil('Set',name,STAT,'c',w,SPM.xX.xKXs);

                            if isempty(SPM.xCon)
                                SPM.xCon = DxCon;
                            else
                                SPM.xCon(end+1) = DxCon;
                            end
                            Ic = [Ic length(SPM.xCon)];
                        end
                    end

                    %-Create t-contrasts
                    %----------------------------------------------------------
                    STAT          = 'T';
                    if isfield(SPM,'Sess')
                        SIGNw         = 1;
                        SIGNl         = {'Positive'};
                    else
                        SIGNw         = [1 -1];
                        SIGNl         = {'Positive','Negative'};
                    end

                    for i = 1:length(cons)

                        % Create a t-contrast for each row of each F-contrast
                        % The resulting contrast image can be used in a 2nd-level analysis
                        Fcon          = cons(i).c;

                        for r = 1:size(Fcon,1)

                            for s = 1:numel(SIGNl)

                                con         = Fcon(r,:)*SIGNw(s);
                                str         = cons(i).name;
                                name        = [str '_',int2str(r)];
                                % [~,idx]     = find(con);
                                % xnames      = xNames(idx);
                                % weights     = con(:,idx);
                                % label       = make_contrast_label(weights,xnames,STAT);
                                % 
                                % if strncmp('Interaction',str,11)
                                % 
                                %     name  = [SIGNl{s}, ' ',str,'_',int2str(r)];
                                % 
                                % elseif strncmp('Any',str,3)
                                % 
                                %     name  = [SIGNl{s}, ' Cell Effect_',int2str(r)];
                                % 
                                % elseif strncmp('Simple',str,6)
                                % 
                                %     name  = [SIGNl{s}, ' Simple Effect_',int2str(r)];
                                % else
                                % 
                                %     sp1   = find(isspace(str), 1);
                                %     name  = [SIGNl{s},' ',str(sp1:end),'_',int2str(r)];
                                % 
                                % end
% % 
                                % name      = [name ' ' label];
                                [w,I]     = spm_conman('ParseCon',con,SPM.xX.xKXs,STAT);
                                if all(I)
                                    DxCon = spm_FcUtil('Set',name,STAT,'c',w,SPM.xX.xKXs);
                                    if isempty(SPM.xCon)
                                        SPM.xCon = DxCon;
                                    else
                                        SPM.xCon(end+1) = DxCon;
                                    end
                                    Ic = [Ic length(SPM.xCon)];
                                end
                            end
                        end
                    end




                elseif SPM.factor(1).levels == 1

                    STAT      = 'F';
                    name      = SPM.factor(1).name;
                    [w,I]     = spm_conman('ParseCon',1,SPM.xX.xKXs,STAT);
                    DxCon     = spm_FcUtil('Set',name,STAT,'c',w,SPM.xX.xKXs);
                    if isempty(SPM.xCon)
                        SPM.xCon = DxCon;
                    else
                        SPM.xCon(end+1) = DxCon;
                    end
                    Ic = [Ic length(SPM.xCon)];

                    STAT      = 'T';
                    SIGNw         = [1 -1];
                    SIGNl         = {'Positive','Negative'};

                    for s = 1:numel(SIGNw)

                        name      = [SIGNl{s} SPM.factor(1).name];
                        [w,I]     = spm_conman('ParseCon',SIGNw(s),SPM.xX.xKXs,STAT);
                        DxCon     = spm_FcUtil('Set',name,STAT,'c',w,SPM.xX.xKXs);
                        if isempty(SPM.xCon)
                            SPM.xCon = DxCon;
                        else
                            SPM.xCon(end+1) = DxCon;
                        end
                        Ic = [Ic length(SPM.xCon)];

                    end


                end

                %-Estimate constrasts
                %----------------------------------------------------------
                if ~isempty(Ic)
                    spm('FnBanner','spm_contrasts.m');
                    SPM = spm_contrasts(SPM,Ic);
                end

            end

            %-Residuals
            %--------------------------------------------------------------
            if S.write_residuals
                SPM.VRes = spm_write_residuals(SPM,NaN);
            end

            %-Computation results
            %--------------------------------------------------------------
            % out.beta  = spm_file({SPM.Vbeta(:).fname}','path',SPM.swd);
            % out.mask  = {fullfile(SPM.swd,SPM.VM.fname)};
            % out.resms = {fullfile(SPM.swd,SPM.VResMS.fname)};
            % if S.write_residuals
            %     out.res = spm_file({VRes(:).fname}','path',SPM.swd);
            % end
            cd(original_dir);
            fprintf('Done\n');
            continue
        end

        if S.write_residuals
            warning('Save residuals option is only implemented for classical inference.');
            S.write_residuals = false;
        end

        %==================================================================
        %     B A Y E S I A N   2nd   L E V E L   E S T I M A T I O N
        %==================================================================
        if strcmpi(S.method,'bayesian_peb')

            SPM = spm_spm_Bayes(SPM);

            %out.spmvar = SPM;
            cd(original_dir);
            fprintf('Done\n');
            continue
        end

        %==================================================================
        %     B A Y E S I A N   1st   L E V E L   E S T I M A T I O N
        %==================================================================
        if strcmpi(S.method,'bayesian_ar')

            %-Analyse specific slices or whole volume
            %--------------------------------------------------------------
            switch char(fieldnames(job.method.Bayesian.space))
                case 'volume'
                    SPM.PPM.space_type  = 'volume';
                    SPM.PPM.block_type  = lower(job.method.Bayesian.space.volume.block_type);
                case 'slices'
                    SPM.PPM.space_type  = 'slices';
                    SPM.PPM.AN_slices   = job.method.Bayesian.space.slices.numbers;
                    SPM.PPM.block_type  = lower(job.method.Bayesian.space.slices.block_type);
                case 'clusters'
                    SPM.PPM.space_type  = 'clusters';
                    SPM.PPM.clustermask = job.method.Bayesian.space.clusters.mask;
                    SPM.PPM.block_type  = lower(job.method.Bayesian.space.clusters.block_type);
                otherwise
                    SPM.PPM.space_type  = 'volume';
                    SPM.PPM.block_type  = 'slices';
            end

            %-Regression coefficient priors
            %--------------------------------------------------------------
            switch job.method.Bayesian.signal
                case 'UGL'
                    SPM.PPM.priors.W  = 'Spatial - UGL';
                case 'GMRF'
                    SPM.PPM.priors.W  = 'Spatial - GMRF';
                case 'LORETA'
                    SPM.PPM.priors.W  = 'Spatial - LORETA';
                case 'WGL'
                    SPM.PPM.priors.W  = 'Spatial - WGL';
                case 'Global'
                    SPM.PPM.priors.W  = 'Voxel - Shrinkage';
                case 'Uninformative'
                    SPM.PPM.priors.W  = 'Voxel - Uninformative';
                otherwise
                    error('Unknown prior for W in Bayesian 1st level estimation.');
            end

            %-Number of AR coefficients
            %--------------------------------------------------------------
            SPM.PPM.AR_P              = job.method.Bayesian.ARP;

            %-AR coefficient priors
            %--------------------------------------------------------------
            if isfield(job.method.Bayesian.noise,'UGL')
                SPM.PPM.priors.A      = 'Spatial - UGL';
            elseif isfield(job.method.Bayesian.noise,'GMRF')
                SPM.PPM.priors.A      = 'Spatial - GMRF';
            elseif isfield(job.method.Bayesian.noise,'LORETA')
                SPM.PPM.priors.A      = 'Spatial - LORETA';
            elseif isfield(job.method.Bayesian.noise,'tissue_type')
                SPM.PPM.priors.A      = 'Discrete';
                SPM.PPM.priors.SY     = char(job.method.Bayesian.noise.tissue_type);
            elseif isfield(job.method.Bayesian.noise,'Robust')
                SPM.PPM.priors.A      = 'Robust';
                SPM.PPM.AR_P          = 0;
                SPM.PPM.update_F      = 1;
            end

            %-Define an empty contrast
            %--------------------------------------------------------------
            NullCon      = spm_FcUtil('Set','','P','c',[],1);
            NullCon.X0   = [];
            NullCon.iX0  = [];
            NullCon.X1o  = [];
            NullCon.eidf = 1;

            SPM.xCon     = [];
            %-Set up contrasts for 2nd-level ANOVA
            %--------------------------------------------------------------
            if strcmp(job.method.Bayesian.anova.second,'Yes') && isfield(SPM,'factor')
                cons = spm_design_contrasts(SPM);
                for i=1:length(cons)
                    % Create a simple contrast for each row of each F-contrast
                    % The resulting contrast image can be used in a 2nd-level analysis
                    Fcon = cons(i).c;
                    for r=1:size(Fcon,1)
                        % Normalise contrast st. sum of positive elements is 1
                        % and sum of negative elements is 1
                        con = Fcon(r,:);
                        con = con / length(find(con==1));

                        % Change name
                        str = cons(i).name;
                        sp1 = find(str==' ', 1);
                        if strcmp(str(1:11),'Interaction')
                            name = ['Positive ',str,'_',int2str(r)];
                        else
                            name = ['Positive',str(sp1:end),'_',int2str(r)];
                        end

                        DxCon      = NullCon;
                        DxCon.name = name;
                        DxCon.c    = con';

                        if isempty(SPM.xCon)
                            SPM.xCon = DxCon;
                        else
                            SPM.xCon(end+1) = DxCon;
                        end
                    end
                end
            end

            %-Set up user-specified simple contrasts
            %--------------------------------------------------------------
            K               = size(SPM.xX.X,2);
            for w = 1:length(job.method.Bayesian.gcon)
                DxCon       = NullCon;
                DxCon.name  = job.method.Bayesian.gcon(w).name;
                convec      = job.method.Bayesian.gcon(w).convec(:);
                if length(convec) == K
                    DxCon.c = convec;
                elseif length(convec) < K
                    fprintf('Zero padding.');                                       %-#
                    DxCon.c = [convec; zeros(K-length(convec),1)];
                else
                    warning(['User-specified contrast nb %d has %d entries '...
                        'but there are %d regressors - ignored.'], w,length(convec),K);
                    DxCon   = [];
                end

                if isempty(SPM.xCon)
                    SPM.xCon = DxCon;
                else
                    SPM.xCon(end+1) = DxCon;
                end
            end

            %-Compute log evidence maps
            %--------------------------------------------------------------
            if strcmp(job.method.Bayesian.LogEv,'Yes')
                SPM.PPM.update_F      = 1;
                SPM.PPM.compute_det_D = 1;
            end

            %-1st level Bayesian ANOVA ?
            %--------------------------------------------------------------
            bayes_anova = 0;
            if strcmp(job.method.Bayesian.anova.first,'Yes')
                bayes_anova           = 1;
                SPM.PPM.update_F      = 1; % Compute evidence for each model
                SPM.PPM.compute_det_D = 1;
            end

            %-Variational Bayes estimation
            %--------------------------------------------------------------
            SPM = spm_spm_vb(SPM);

            %-Bayesian ANOVA using model comparison
            %--------------------------------------------------------------
            if bayes_anova
                % We don't want to estimate contrasts for each different model
                SPM.xCon = [];
                spm_vb_ppm_anova(SPM);
            end
        end

        cd(original_dir);
        fprintf('Done\n')
    end
end

% function label = make_contrast_label(con, xNames, stat)
% % stat: 'T' or 'F'  (default 'F')
% if nargin < 3, stat = 'F'; end
% mchr = char(8722); % '−' minus
% 
% if isvector(con)
%     v   = con(:).';
%     msk = v~=0;
%     sel = xNames(msk);
%     w   = v(msk);
% 
%     % Parse selected regressors 'Sn(i) A-B*bf(j)'
%     [A,B] = parseAB(sel);
% 
%     %=== NEW: detect single cell (unit vector) ===
%     if numel(w)==1 && abs(w)==1
%         % One cell effect
%         label = sprintf('[%s×%s]',A{1},B{1});
%         return
%     end
%     %=== END NEW ===
% 
%     % Two-level factors expected
%     uA = unique(A,'stable');  % e.g. {'VI','OI'}
%     uB = unique(B,'stable');  % e.g. {'W','C'}
%     if numel(uA)~=2 || numel(uB)~=2
%         label = ''; return
%     end
% 
%     % Map weights to fixed cell order [A1B1 A1B2 A2B1 A2B2]
%     want = {uA{1},uB{1}; uA{1},uB{2}; uA{2},uB{1}; uA{2},uB{2}};
%     W = nan(1,4);
%     for j = 1:4
%         idx = strcmp(A,want{j,1}) & strcmp(B,want{j,2});
%         if any(idx), W(j) = sum(w(idx)); end
%     end
%     if any(isnan(W)), label = ''; return, end
% 
%     s = sign(W);  % pattern by sign
% 
%     % AVG
%     if isequal(s,[1 1 1 1])
%         label = ''; return
%     end
% 
%     switch upper(stat)
%         case 'T'
%             if     isequal(s,[ 1  1 -1 -1]), label = sprintf('[%s>%s]',uA{1},uA{2}); return
%             elseif isequal(s,[-1 -1  1  1]), label = sprintf('[%s<%s]',uA{1},uA{2}); return
%             elseif isequal(s,[ 1 -1  1 -1]), label = sprintf('[%s>%s]',uB{1},uB{2}); return
%             elseif isequal(s,[-1  1 -1  1]), label = sprintf('[%s<%s]',uB{1},uB{2}); return
%             elseif isequal(s,[ 1 -1 -1  1]), label = sprintf('[(%s%s%s)*%s > (%s%s%s)*%s]',uB{1},mchr,uB{2},uA{1},uB{1},mchr,uB{2},uA{2}); return
%             elseif isequal(s,[-1  1  1 -1]), label = sprintf('[(%s%s%s)*%s > (%s%s%s)*%s]',uB{1},mchr,uB{2},uA{2},uB{1},mchr,uB{2},uA{1}); return
%             elseif isequal(s,[1 -1 ]),  label = sprintf('[%s>%s]',uA{1},uA{2}); return
%             elseif isequal(s,[-1 1]),  label = sprintf('[%s<%s]',uA{1},uA{2}); return
%             % elseif isequal(s,[0 0 1 -1]),    label = sprintf('[%s>%s]',uA{1},uA{2}); return
%             % elseif isequal(s,[0 0 -1 1]),    label = sprintf('[%s<%s]',uA{1},uA{2}); return
%             % elseif isequal(s,[1 0 -1  0]),   label = sprintf('[%s>%s]',uA{1},uA{2}); return
%             % elseif isequal(s,[-1 0 1  0]),   label = sprintf('[%s<%s]',uA{1},uA{2}); return
%             % elseif isequal(s,[0 1 0 -1]),    label = sprintf('[%s>%s]',uA{1},uA{2}); return
%             % elseif isequal(s,[0 -1 0 1]),    label = sprintf('[%s<%s]',uA{1},uA{2}); return
%             else
%                 label = ''; return
%             end
%         case 'F'
%             if     any(rowmatch(s,[ 1  1 -1 -1; -1 -1  1  1]))
%                 label = sprintf('[%s≠%s]',uA{1},uA{2}); return
%             elseif any(rowmatch(s,[ 1 -1  1 -1; -1  1 -1  1]))
%                 label = sprintf('[%s≠%s]',uB{1},uB{2}); return
%             elseif any(rowmatch(s,[ 1 -1 -1  1; -1  1  1 -1]))
%                 label = sprintf('[(%s%s%s)*%s ≠ (%s%s%s)*%s]',uB{1},mchr,uB{2},uA{1},uB{1},mchr,uB{2},uA{2}); return
%             else
%                 label = ''; return
%             end
%         otherwise
%             label = ''; return
%     end
% 
% else
%     % F-contrast matrix
%     colmask = any(con~=0,1);
%     M = con(:,colmask);
%     % ANY: diagonal selector (each row picks a unique column with a single nonzero)
%     isDiagRows = all(sum(M~=0,2)==1);
%     isDiagCols = all(sum(M~=0,1)==1);
%     if isDiagRows && isDiagCols
%         label = '';  % ANY
%     else
%         label = '';  % keep simple and neutral
%     end
% end
% 
% % helpers
% function tf = rowmatch(v, M)
% % true if v matches any row of M
% tf = any(all(bsxfun(@eq, M, v),2));
% 
% 
% function [A,B] = parseAB(sel)
% n = numel(sel); A = cell(1,n); B = cell(1,n);
% for k = 1:n
%     t = regexp(sel{k},'^Sn\(\d+\)\s+(.+)\*bf\(\d+\)$','tokens','once');
%     ab = regexp(t{1},'-','split');
%     A{k} = ab{1};
%     B{k} = ab{2};
% end



function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

if contains(mode,'-default')
    D{end+1,1}  = 'S.method        = ''classical'';';
    D{end+1,1}  = 'S.write_residuals = false;';

end
D{end+1,1}  = '';
D{end+1,1}  = 'D = dot_glm_estimate(S);';