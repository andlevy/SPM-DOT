function [D] = dot_glm_first_design(S)

% dot_glm_first_design - Specify and save the first-level GLM design for fNIRS data
%
% FORMAT: D = dot_glm_first_design(S)
%
% Inputs:
%   S                   - Settings structure with fields:
%       .chrom          - Cell array of chromophores to analyse 
%                         (e.g. {'hbo','hbr','cbsi'})
%       .save_path      - Path where design matrices and SPM.mat files 
%                         will be saved (default: D.save.path)
%       .save_overwrite - Boolean. If true, overwrite existing SPM.mat 
%                         files in save_path (default: true)
%
%       .timing.microt  - Number of microtime bins per scan (default: 16)
%       .timing.microt0 - Reference bin for microtime (default: 8)
%
%       .bases.type     - Basis function type ('hrf','fourier','gamma','fir')
%       .bases.order    - Order of basis set (e.g. 1 = canonical HRF only)
%       .bases.length   - Duration (in seconds) of basis set
%
%       .volterra       - Volterra expansion order (default: 1)
%       .global         - Global normalisation method ('None', etc.)
%       .mthresh        - Proportion threshold for implicit masking (default: 0.8)
%       .mask           - Cell array with explicit mask filename(s) (default: {[]})
%       .cvi            - Autocorrelation model (default: 'None')
%       .hpf            - High-pass filter cutoff (secs) (default: 128)
%
% Output:
%   D                   - Updated data structure with fields:
%                           .glm.spm.(chrom) = path to SPM.mat file 
%                                               created for each chromophore
%
% Notes:
%   - Loads a pre-processed fNIRS dataset (via dot_load) and constructs 
%     a subject-level design matrix using SPM conventions.
%   - For each chromophore specified in S.chrom, a separate SPM.mat file 
%     is created and stored under S.save_path/<CHROM>/SPM.mat.
%   - Multiple conditions and regressors are loaded from files referenced 
%     in D.glm.multicond and D.glm.multireg.
%   - Explicit masks can be supplied in S.mask; otherwise implicit masking 
%     is applied using S.mthresh.
%   - If called with 'S', the function returns a structure with default fields.
%   - If called with 'genscript' mode, returns a cell array of script lines 
%     for reproducing a standard GLM setup.

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    D               = genscript(S);
    return
end

try S.chrom;                 catch, S.chrom                 = {'hbo','hbr','cbsi'}; end
try S.save_path;             catch, S.save_path             = '';       end
try S.save_overwrite;        catch, S.save_overwrite        = true;     end
try S.timing.microt;         catch, S.timing.microt         = 16;       end
try S.timing.microt0;        catch, S.timing.microt0        = 8;        end
try S.bases.type;            catch, S.bases.type            = 'hrf';    end
try S.bases.order;           catch, S.bases.order           = 1;        end
try S.bases.length;          catch, S.bases.length          = 32;       end
try S.volterra;              catch, S.volterra              = 1;        end
try S.global;                catch, S.global                = 'None';   end
try S.mthresh;               catch, S.mthresh               = 0.8;      end
try S.mask;                  catch, S.mask                  = {[]};     end
try S.cvi;                   catch, S.cvi                   = 'None';   end
try S.hpf;                   catch, S.hpf                   = 128;      end


if settings_only
    D = gencode(S)';
    return
end

% Welcome
%--------------------------------------------------------------------------
dot_banner('progress',mfilename)

% Load D structure
%--------------------------------------------------------------------------
D       = dot_load(S);

if isempty(S.save_path)
    S.save_path = D.save.path;
end

chrom = intersect(fieldnames(D.glm.scan),S.chrom);
for c = 1:numel(chrom)

    % Save Path
    %----------------------------------------------------------------------
    save_path = fullfile(S.save_path,upper(chrom{c}));
    if ~exist(save_path,'dir')
        mkdir(save_path)
    end
    cwd = pwd;
    cd(save_path)

    %-Ask about overwriting files from previous analyses
    %----------------------------------------------------------------------
    if exist(fullfile(pwd,'SPM.mat'),'file')
        if S.save_overwrite
            warning('Current directory contains existing SPM file (overwritting)')
        else
            error(['Current directory contains existing SPM file set ' ...
                'S.save_overwrite to true in order to proceed']);
            SPM = [];
            return
        end
    end

    %-Delete old analysis files
    %----------------------------------------------------------------------
    files = {'^mask\..{3}$','^ResMS\..{3}$','^RPV\..{3}$',...
        '^beta_.{4}\..{3}$','^con_.{4}\..{3}$','^ResI_.{4}\..{3}$',...
        '^ess_.{4}\..{3}$', '^spm\w{1}_.{4}\..{3}$'};

    for i=1:length(files)
        j = spm_select('List',pwd,files{i});
        for k=1:size(j,1)
            spm_unlink(deblank(j(k,:)));
        end
    end

    SPM = [];
    %-Timing parameters & Basis functions
    %======================================================================
    %-Repeat time
    %----------------------------------------------------------------------
    SPM.xY.RT       = D.Y(1).time(2) - D.Y(1).time(1);

    %-Basis function parameters
    %----------------------------------------------------------------------
    SPM.xBF.UNITS = 'secs';
    SPM.xBF.T     = S.timing.microt;
    SPM.xBF.T0    = S.timing.microt0;

    %-Basis functions
    %----------------------------------------------------------------------
    bf = S.bases.type;
    if strcmp(bf,'none')
        SPM.xBF.name = 'NONE';
    elseif strcmp(bf,'hrf')
        switch S.bases.order
            case 1
                SPM.xBF.name = 'hrf';
            case 2
                SPM.xBF.name = 'hrf (with time derivative)';
            case 3
                SPM.xBF.name = 'hrf (with time and dispersion derivatives)';
            otherwise
                error('Unknown HRF derivative choices.');
        end
    else
        switch bf
            case 'fourier'
                SPM.xBF.name = 'Fourier set';
            case 'fourier_han'
                SPM.xBF.name = 'Fourier set (Hanning)';
            case 'gamma'
                SPM.xBF.name = 'Gamma functions';
            case 'fir'
                SPM.xBF.name = 'Finite Impulse Response';
            otherwise
                error('Unknown basis functions.');
        end
        SPM.xBF.length = job.bases.(bf).length;
        SPM.xBF.order  = job.bases.(bf).order;
    end

    %-Model interactions (Volterra)
    %----------------------------------------------------------------------
    SPM.xBF.Volterra = S.volterra;

    %-Data & Design
    %======================================================================
    % if ~S.designonly
    SPM.xY.P = [];
    % end

    nSess = numel(D.glm.scan.(chrom{c}).sess);

    for i = 1: nSess

        sess                = struct();
        sess.scans          = D.glm.scan.(chrom{c}).sess{i};
        sess.multicondition = D.glm.multicond.sess(i);
        if isfield(D.glm,'multireg') && ~isempty(D.glm.multireg)
            sess.multiregressor = D.glm.multireg.sess(i);
        else
            sess.multiregressor = {};
        end
        sess.cond           = struct('name',{},'onset',{},'duration',{},'tmod',{},'pmod',{},'orth',{});


        %-Image filenames
        %------------------------------------------------------------------
        % if S.designonly
        %     SPM.nscan(i) = sess.nscan;
        % else

        SPM.nscan(i) = numel(sess.scans);
        if SPM.nscan(i) == 1
            [~,~,ext] = spm_fileparts(sess.scans{1});
            switch ext
                case '.nii'
                    sess.scans   = cellstr(spm_select('Expand',sess.scans{1}));
                    SPM.nscan(i) = numel(sess.scans);
                case '.mat'
                    load(sess.scans{1},'VY');
                    SPM.nscan(i) = size(VY.y,1);
                case '.gii'
                    g            = gifti(sess.scans{1});
                    SPM.nscan(i) = size(g.cdata,1);
                otherwise
                    error("specified data format is not supported")
            end
        end
        SPM.xY.P     = strvcat(SPM.xY.P,sess.scans{:});
        % end
        if SPM.nscan(i) == 1
            error('Not enough scans in session %d.',i);
        end

        %-Multiple conditions (structure from a MAT-file)
        %------------------------------------------------------------------
        if ~isempty(sess.multicondition{1})

            %-Load MAT-file
            %--------------------------------------------------------------
            try
                multicond = load(sess.multicondition{1});
            catch
                error('Cannot load %s',sess.multicondition{1});
            end

            %-Check structure content
            %--------------------------------------------------------------
            if ~all(isfield(multicond, {'names','onsets','durations'})) || ...
                    ~iscell(multicond.names) || ...
                    ~iscell(multicond.onsets) || ...
                    ~iscell(multicond.durations) || ...
                    ~isequal(numel(multicond.names), numel(multicond.onsets), ...
                    numel(multicond.durations))
                error(['Multiple conditions MAT-file ''%s'' is invalid:\n',...
                    'File must contain names, onsets, and durations '...
                    'cell arrays of equal length.\n'],sess.multicondition{1});
            end

            for j=1:numel(multicond.onsets)

                %-Mutiple Conditions: names, onsets and durations
                %----------------------------------------------------------
                cond.name     = multicond.names{j};
                if isempty(cond.name)
                    error('MultiCond file: sess %d cond %d has no name.',i,j);
                end
                cond.onset    = multicond.onsets{j};
                if isempty(cond.onset)
                    error('MultiCond file: sess %d cond %d has no onset.',i,j);
                end
                cond.duration = multicond.durations{j};
                if isempty(cond.onset)
                    error('MultiCond file: sess %d cond %d has no duration.',i,j);
                end

                %-Mutiple Conditions: Time Modulation
                %----------------------------------------------------------
                if ~isfield(multicond,'tmod')
                    cond.tmod = 0;
                else
                    try
                        cond.tmod = multicond.tmod{j};
                    catch
                        error('Error specifying time modulation.');
                    end
                end

                %-Mutiple Conditions: Parametric Modulation
                %----------------------------------------------------------
                cond.pmod = [];
                % if isfield(multicond,'pmod')
                %     try
                %         %-Check if a PM is defined for that condition
                %         if (j <= numel(multicond.pmod)) && ...
                %                 ~isempty(multicond.pmod(j).name)
                %             for ii = 1:numel(multicond.pmod(j).name)
                %                 cond.pmod(ii).name  = multicond.pmod(j).name{ii};
                %                 cond.pmod(ii).param = multicond.pmod(j).param{ii};
                %                 cond.pmod(ii).poly  = multicond.pmod(j).poly{ii};
                %             end
                %         end
                %     catch
                %         warning('Error specifying parametric modulation.');
                %         rethrow(lasterror);
                %     end
                % end

                %-Mutiple Conditions: Orthogonalisation of Modulations
                %----------------------------------------------------------
                if isfield(multicond,'orth') && (j <= numel(multicond.orth))
                    cond.orth    = multicond.orth{j};
                else
                    cond.orth    = true;
                end

                %-Append to singly-specified conditions
                %----------------------------------------------------------
                if ~isfield(sess,'cond')
                    sess.cond(1) = cond;
                else
                    sess.cond(end+1) = cond;
                end
            end
        end

        %-Conditions
        %------------------------------------------------------------------
        U = [];

        for j = 1:numel(sess.cond)

            %-Name, Onsets, Durations
            %--------------------------------------------------------------
            cond      = sess.cond(j);
            U(j).name = {cond.name};
            U(j).ons  = cond.onset(:);
            U(j).dur  = cond.duration(:);
            U(j).orth = cond.orth;
            if isempty(U(j).orth), U(j).orth = true; end
            if length(U(j).dur) == 1
                U(j).dur = repmat(U(j).dur,size(U(j).ons));
            elseif numel(U(j).dur) ~= numel(U(j).ons)
                error('Mismatch between number of onset and number of durations.');
            end

            %-Modulations
            %--------------------------------------------------------------
            P  = [];
            q1 = 0;
            %-Time Modulation
            switch S.timing.units
                case 'secs'
                    sf    = 1 / 60;
                case 'scans'
                    sf    = S.timing.RT / 60;
                otherwise
                    error('Unknown unit "%s".',S.timing.units);
            end
            if cond.tmod > 0
                P(1).name = 'time';
                P(1).P    = U(j).ons * sf;
                P(1).h    = cond.tmod;
                q1        = 1;
            end
            %-Parametric Modulations
            if ~isempty(cond.pmod)
                for q = 1:numel(cond.pmod)
                    q1 = q1 + 1;
                    P(q1).name = cond.pmod(q).name;
                    P(q1).P    = cond.pmod(q).param(:);
                    P(q1).h    = cond.pmod(q).poly;
                end
            end
            %-None
            if isempty(P)
                P.name = 'none';
                P.h    = 0;
            end

            U(j).P = P;

        end

        SPM.Sess(i).U = U;

        %-User-specified regressors
        %------------------------------------------------------------------
        C     = [];
        Cname = {};
        if isfield(sess,'regress')
            for q = 1:numel(sess.regress)
                Cname{q} = sess.regress(q).name;
                if numel(sess.regress(q).val(:)) ~= SPM.nscan(i)
                    error('Length of regressor is not commensurate with data points.');
                end
                C        = [C, sess.regress(q).val(:)];
            end
        end

        %-Multiple regressors (from a TXT/MAT-file)
        %------------------------------------------------------------------
        if ~isempty(sess.multiregressor)
            for q=1:numel(sess.multiregressor)
                tmp   = load(sess.multiregressor{q});
                names = {};
                if isstruct(tmp) % .mat
                    if isfield(tmp,'R')
                        R = tmp.R;
                        if isfield(tmp,'names')
                            names = tmp.names;
                        end
                    elseif isfield(tmp,'xY')
                        R = tmp.xY.u;
                        names = {tmp.xY.name};
                    elseif isfield(tmp,'PPI')
                        R    = [tmp.PPI.ppi tmp.PPI.Y tmp.PPI.P];
                        names = {...
                            ['PPI Interaction: ' tmp.PPI.name],...
                            ['Main Effect: ' tmp.PPI.xY.name ' BOLD'],...
                            'Main Effect: "psych" condition'};
                    else
                        error(['Variable ''R'' not found in multiple ' ...
                            'regressor file ''%s''.'], sess.multiregressor{q});
                    end
                elseif isnumeric(tmp) % .txt
                    R     = tmp;
                end

                if size(R,1) ~= SPM.nscan(i)
                    error('Length of regressor is not commensurate with data points.');
                end
                if ~isempty(names) && numel(names) ~= size(R,2)
                    warning('Mismatch between number of regressors and their names.');
                    names = {};
                end
                C  = [C, R];
                if numel(sess.multiregressor) == 1
                    nb_mult = '';
                else
                    nb_mult = sprintf('_%d',q);
                end
                for j=1:size(R,2)
                    if isempty(names)
                        Cname{end+1} = sprintf('R%d%s',j,nb_mult);
                    else
                        Cname{end+1} = sprintf('%s%s',names{j},nb_mult);
                    end
                end
            end
        end

        SPM.Sess(i).C.C    = C;
        SPM.Sess(i).C.name = Cname;

    end


    %-Factorial design
    %----------------------------------------------------------------------
    if  ~isempty(D.glm.factors.sess{i})
        factor = D.glm.factors.sess{i};
        for i=1:numel(factor)
            SPM.factor(i).name   = factor(i).name;
            SPM.factor(i).levels = factor(i).levels;
        end
        if prod([SPM.factor.levels]) ~= numel(SPM.Sess(1).U)
            error('Factors do not match conditions');
        end
    else
        SPM.factor = [];
    end

    %-Globals
    %----------------------------------------------------------------------
    SPM.xGX.iGXcalc = S.global;

    %-Masking threshold
    %----------------------------------------------------------------------
    SPM.xM.gMT      = S.mthresh;

    %-High Pass filter
    %----------------------------------------------------------------------
    for i = 1:nSess
        SPM.xX.K(i).HParam = S.hpf;
    end

    %-Autocorrelation
    %----------------------------------------------------------------------
    SPM.xVi.form = S.cvi;

    %-Setting up the GLM
    %======================================================================
    SPM = spm_fmri_spm_ui(SPM);

    %-Explicit mask
    %----------------------------------------------------------------------
    % if ~S.designonly
        if ~isempty(S.mask{1})
            SPM.xM.VM         = spm_data_hdr_read(S.mask{1});
            SPM.xM.xs.Masking = [SPM.xM.xs.Masking, '+explicit mask'];
        end
    % end

    %-Save SPM.mat
    %----------------------------------------------------------------------
    SPM.swd    = pwd;
    fprintf('%-40s: ','Saving SPM configuration')                           %-#
    fmt = spm_get_defaults('mat.format');
    s   = whos('SPM');
    if s.bytes > 2147483647, fmt = '-v7.3'; end
    try
        save('SPM.mat','SPM', fmt);
    catch
        pause(1)
        save('SPM.mat','SPM', fmt);
    end
    fprintf('%30s\n','...SPM.mat saved')                                    %-#
    fprintf('%-40s: %30s\n','Completed',spm('time'))                        %-#


      dot_glm_concatenate(fullfile(SPM.swd,'SPM.mat'), D.glm.nScan)

    % spm_fmri_concatenate(fullfile(SPM.swd,'SPM.mat'), D.glm.nScan)

    D.glm.spm.(chrom{c}) = fullfile(SPM.swd,'SPM.mat');

end

dot_save(D,S)

%-Change back directory
%--------------------------------------------------------------------------
cd(cwd);

function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

if contains(mode,'-default')

    D{end+1,1}  = 'S.save_path      = fullfile(SDirs{iS},''3_GLM'');';
    D{end+1,1}  = 'S.save_overwrite = true;';
    D{end+1,1}  = 'S.timing.units   = ''secs'';';
    D{end+1,1}  = 'S.timing.microt  = 16;';
    D{end+1,1}  = 'S.timing.microt0 = 8;';
    D{end+1,1}  = 'S.bases.type     = ''hrf'';';
    D{end+1,1}  = 'S.bases.order    = 1;';
    D{end+1,1}  = 'S.bases.length   = 32;';
    D{end+1,1}  = 'S.volterra       = 1;';
    D{end+1,1}  = 'S.hpf            = 128;';
    D{end+1,1}  = 'S.global         = ''None'';';
    D{end+1,1}  = 'S.mthresh        = 0.8;';
    D{end+1,1}  = 'S.mask{1}        = [];';
    D{end+1,1}  = 'S.cvi            = .4;';
    D{end+1,1}  = 'S.chrom          = {''hbo'',''hbr'',''cbsi''};';

end

D{end+1,1}  = 'D      = dot_glm_first_design(S);';




