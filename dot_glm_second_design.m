function G = dot_glm_second_design(S)


settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    G               = genscript(S);
    return
end


try S.G.init;                    catch, S.G.init     = false;           end  % true to create a fresh group container
try S.G.path;                    catch, S.G.path     = '';              end  % folder to save or load group container
try S.G.expr;                    catch, S.G.expr     = 'groupdot.mat';  end  % filename for group container when saving or regex when loading
try S.design;                    catch, S.design     = 'oneway';        end  % 'oneway' or 'factorial' (factorial branch not yet implemented)

% try S.save.path;                 catch, S.save.path  = '';              end  % parent folder for group-level SPM folders
% try S.factor;                    catch, S.factor     = [];              end  % only used for the commented factorial code path
% try S.cell;                      catch, S.cell       = [];              end  % only used for the commented factorial code path

if settings_only
    G = gencode(S)';
    return
end

dot_banner('progress',mfilename)

% Load up subject-level data
%--------------------------------------------------------------------------
D       = dot_load(S);

% Initialise or load up group-level data
%--------------------------------------------------------------------------
if isfield(S.G,'init') && S.G.init
    G = struct();
    if ~exist(S.G.path)
        mkdir(S.G.path)
    end
    save(fullfile(S.G.path,S.G.expr),'G')

    optodes = {};
    for iD = 1:numel(D)

        optodes{iD,1} =  D{iD}.modalityinfo.nirs.optodes_reg;

    end
    
    G.modalityinfo.nirs.optodes_reg = dot_optode_grandmean(optodes);

else
    G = dot_load(S.G);
end

% Get factorial design and contrasts from first subject
%--------------------------------------------------------------------------
chrom = fieldnames(D{1}.glm.spm);

% Loop over chromophores
%--------------------------------------------------------------------------
save_path = S.G.path;

for c = 1:numel(chrom)

    SPM = {}; spm_swd = {};
    for d = 1:numel(D)
        SPM{d}     = dot_load(D{d}.glm.spm.(chrom{c}));
        spm_swd{d} = SPM{d}.swd;
    end

    factors     = D{1}.glm.factors.sess{1};
    xCon        = SPM{1}.xCon;
    STAT        = extractfield(xCon,'STAT');
    name        = extractfield(xCon,'name');

    if strcmpi(S.design, 'oneway')

        % Get contrast names
        %------------------------------------------------------------------
        con     = struct();
        fact    = struct();

        effectname    = 'Average effect of condition_1';
        ieffect       = strcmp(STAT,'T') & strcmpi(name,effectname);
        con(1).fname  = xCon(ieffect).Vcon.fname;
        con(1).effect = 'All Effect';
        con(1).factor.name   = 'Average';
        con(1).factor.levels = 1;

        effectname              = ['Interaction: ' factors(1).name ' x ' factors(2).name '_1'];
        ieffect                 = strcmp(STAT,'T') & strncmpi(name,effectname,length(effectname));
        con(end+1).fname        = xCon(ieffect).Vcon.fname;
        con(end).effect         = ['Interaction Effect ' factors(1).name ' x ' factors(2).name];
        con(end).factor.name    = ['Interaction Effect ' factors(1).name ' x ' factors(2).name];
        con(end).factor.levels  = 1;

        for f  = 1:numel(factors)

            effectname              = ['Main effect of ' factors(f).name '_1'];
            ieffect                 = strcmp(STAT,'T') & strncmpi(name,effectname,length(effectname));
            con(end+1).fname        = xCon(ieffect).Vcon.fname;
            con(end).effect         = ['Main Effect ' factors(f).name];
            con(end).factor.name    = ['Main Effect ' factors(f).name];
            con(end).factor.levels  = 1;

        end

        if any(contains(name,'Simple Effect'))
            simpnames = name(contains(name,'Simple Effect'));
            for s = 1:numel(simpnames)
                ieffect  = strcmp(STAT,'T') & strcmpi(name,simpnames{s});
                ieffect  = find(ieffect);
                ieffect  = ieffect(s);
                con(end+1).fname        = xCon(ieffect).Vcon.fname;
                con(end).effect         = [simpnames{s} num2str(s)] ;
                con(end).factor.name    = simpnames{s} ;
                con(end).factor.levels  = 1;
            end
        end

        if any(contains(name,'Cell Effect'))
            cellnames = name(contains(name,'Cell Effect'));
            for s = 1:numel(cellnames)

                ieffect                 = strcmp(STAT,'T') & strcmpi(name,cellnames{s});
                ieffect                 = find(ieffect);

                con(end+1).fname        = xCon(ieffect).Vcon.fname;
                con(end).effect         = [cellnames{s} num2str(s)] ;
                con(end).factor.name    = cellnames{s} ;
                con(end).factor.levels  = 1;

            end
        end

        % configure matlabbatch
        %----------------------
        for m = 1:numel(con)

            % Save dir
            %-----------------------------------------------------------
            SaveDir{m} = char(fullfile(save_path,upper(chrom{c}),con(m).effect));
            if ~exist(SaveDir{m},'dir')

                mkdir(SaveDir{m})

            else

                cd(SaveDir{m})
                warning('Deleting old analysis files')

                % delete old analysis files
                %-------------------------------
                files = {'^SPM.mat','^mask\..{3}$','^ResMS\..{3}$','^RPV\..{3}$',...
                    '^beta_.{4}\..{3}$','^con_.{4}\..{3}$','^ResI_.{4}\..{3}$',...
                    '^ess_.{4}\..{3}$', '^spm\w{1}_.{4}\..{3}$'};

                for i = 1:length(files)

                    j = spm_select('List',pwd,files{i});

                    for k = 1:size(j,1)

                        spm_unlink(deblank(j(k,:)));

                    end
                end

            end

            % Get subject contrasts
            %-----------------------------------------------------------
            scans =  cellstr(spm_select('FPList',spm_swd,con(m).fname));

            % Specify batch
            %-----------------------------------------------------------
            matlabbatch  = {};
            matlabbatch{1}.spm.stats.factorial_design.dir                    = SaveDir(m);
            matlabbatch{1}.spm.stats.factorial_design.des.t1.scans           = scans;
            matlabbatch{1}.spm.stats.factorial_design.cov                    = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
            matlabbatch{1}.spm.stats.factorial_design.multi_cov              = struct('files', {}, 'iCFI', {}, 'iCC', {});
            matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none     = 1;
            matlabbatch{1}.spm.stats.factorial_design.masking.im             = 1;
            matlabbatch{1}.spm.stats.factorial_design.masking.em             = {''};
            matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit         = 1;
            matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
            matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm        = 1;

            spm_jobman('run',matlabbatch)

            G.glm.spm.(chrom{c}){m} = fullfile(SaveDir{m},'SPM.mat');

            load(G.glm.spm.(chrom{c}){m})
            SPM.swd    = SaveDir{m};
            SPM.factor = con(m).factor;
            save(G.glm.spm.(chrom{c}){m},'SPM')

        end


    elseif strcmpi(S.design, 'factorial')

        % if one factor design trasnpose dimension of cell to help with level
        % determination
        %--------------------------------------------------------------------------
        cells = S.cell;
        if size(cells,1) == 1 & size(cells,2) > 1
            cells               = cells';
        end

        nlevels                 = [size(cells,1) size(cells,2) size(cells,3)];
        nfactors                = numel(S.factor);

        if nfactors > 3
            error('More than 3 factor designs are not supported')
        end

        scans = cell(nlevels);
        nSub  = numel(S.SPM);
        for s = 1:nSub

            load(S.SPM{s})

            for f1 = 1:size(cells,1)
                for f2 = 1:size(cells,2)
                    for f3 = 1:size(cells,3)

                        names  = {};
                        fnames = {};

                        if strcmpi(cells(f1,f2,f3).type,'beta')

                            names   = extractfield(SPM.Vbeta,'descrip')';
                            names   = regexp(names,'(?<=Sn\(\d+\)).*','match','once');
                            fnames  = fullfile(SPM.swd,extractfield(SPM.Vbeta,'fname'));

                        elseif strcmpi(cells(f1,f2,f3).type,'con')

                            names   = extractfield(SPM.xCon,'name')';

                        end

                        fnames      = fnames(contains(names,cells(f1,f2,f3).name,"IgnoreCase",true));


                        scans{f1,f2,f3}{end+1,1} = fnames{:};

                    end
                end
            end
        end

        if ~exist(S.save_dir,'dir')

            % make directory if doesnt exist
            %-------------------------------
            mkdir(S.save_dir)

        else
            cd(S.save_dir)
            warning('Deleting old analysis files')

            % delete old analysis files
            %-------------------------------
            files = {'^SPM.mat','^mask\..{3}$','^ResMS\..{3}$','^RPV\..{3}$',...
                '^beta_.{4}\..{3}$','^con_.{4}\..{3}$','^ResI_.{4}\..{3}$',...
                '^ess_.{4}\..{3}$', '^spm\w{1}_.{4}\..{3}$'};

            for i = 1:length(files)

                j = spm_select('List',pwd,files{i});

                for k = 1:size(j,1)

                    spm_unlink(deblank(j(k,:)));

                end
            end

        end

        %==========================================================================
        %                       Complete matlabbatch
        %==========================================================================
        matlabbatch{1}.spm.stats.factorial_design.dir = cellstr(S.save_dir);

        % Specify factorial structure
        %==========================================================================
        for f = 1:numel(S.factor)

            variance = [];
            if      strcmpi(S.factor(f).variance,'equal')
                variance = 0;
            elseif  strcmpi(S.factor(f).variance,'unequal')
                variance = 1;
            else
                warning('did not recognise unequal variance specification, assuming unequal variance')
                variance = 1;
            end

            matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(f).name       = S.factor(f).name;
            matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(f).levels     = S.factor(f).levels;
            matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(f).dept       = S.factor(f).dependence;
            matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(f).variance   = variance;
            matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(f).gmsca      = 0;
            matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(f).ancova     = 0;

        end

        % Specify data
        %==========================================================================
        i = 1;
        if     nfactors == 1

            for f1 = 1:nlevels(1)

                matlabbatch{1}.spm.stats.factorial_design.des.fd.icell(i).levels    = f1;
                matlabbatch{1}.spm.stats.factorial_design.des.fd.icell(i).scans     = scans{f1};

                i = i +1;
            end

        elseif nfactors == 2

            for f1 = 1:nlevels(1)
                for f2 = 1:nlevels(2)

                    matlabbatch{1}.spm.stats.factorial_design.des.fd.icell(i).levels    = [f1 f2];
                    matlabbatch{1}.spm.stats.factorial_design.des.fd.icell(i).scans     = scans{f1,f2};

                    i = i +1;
                end
            end

        elseif nfactors == 3

            for f1 = 1:nlevels(1)
                for f2 = 1:nlevels(2)
                    for f3 = 1:nlevels(3)

                        matlabbatch{1}.spm.stats.factorial_design.des.fd.icell(i).levels    = [f1 f2 f3];
                        matlabbatch{1}.spm.stats.factorial_design.des.fd.icell(i).scans     = scans{f1,f2,f3};

                        i = i +1;

                    end
                end
            end

        end

        % Generate contrasts of effects
        %==========================================================================
        matlabbatch{1}.spm.stats.factorial_design.des.fd.contrasts          = 1;

        % Append covariates of interest
        %==========================================================================
        matlabbatch{1}.spm.stats.factorial_design.cov                       = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
        matlabbatch{1}.spm.stats.factorial_design.multi_cov                 = struct('files', {}, 'iCFI', {}, 'iCC', {});

        % Masking
        %==========================================================================
        matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none        = 1;
        matlabbatch{1}.spm.stats.factorial_design.masking.im                = 1;
        matlabbatch{1}.spm.stats.factorial_design.masking.em                = {''};

        % Global scaling
        %==========================================================================
        matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit            = 1;
        matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no    = 1;
        matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm           = 1;


        spm_jobman('run',matlabbatch)


        load(fullfile(S.save_dir,'SPM.mat'))
        SPM.swd = S.save_dir;
        save(fullfile(S.save_dir,'SPM.mat'),'SPM')


    end

    % for s = 1:numel(SaveDir)
    %
    %     G.glm.spm.(chrom{c}){s} = fullfile(SaveDir{s},'SPM.mat');
    %
    %     load(G.glm.spm.(chrom{c}){s})
    %     SPM.swd = SaveDir{s};
    %     save(G.glm.spm.(chrom{c}){s},'SPM')
    %
    % end
end

save(fullfile(S.G.path,S.G.expr),'G')


function D = genscript(mode)

D = dot_pipeline_gen_init(mode,2);

if contains(mode,'-default')

    D{end+1,1}  = 'S.design          = ''oneway'';';
    D{end+1,1}  = 'S.G.init          = true;';
    D{end+1,1}  = 'S.G.path          = fullfile(GDir,''3_GLM'');';
    D{end+1,1}  = 'S.G.expr          = ''groupdot.mat'';';
    % D{end+1,1}  = 'S.save.path       = fullfile(GDir,''3_GLM'');';

end

D{end+1,1}   = '';
D{end+1,1}   = 'D = dot_glm_second_design(S);';
