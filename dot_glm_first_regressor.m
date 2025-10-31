function  D = dot_glm_first_regressor(S)

% dot_glm_first_regressor - Build nuisance regressors for GLM analysis
%
% FORMAT: D = dot_glm_first_regressor(S)
%
% Inputs:
%   S                     - Settings structure with fields:
%       .D                - Input data structure (from dot_load)
%       .data{d}          - Cell array of channel specifications:
%           .modality     - Data modality (e.g. 'phys', 'nirs')
%           .chtype       - Channel type (e.g. 'HR','GSR')
%           .chlabel      - Label for channel(s)
%           .class        - (optional) grouping label, used in naming
%       .transform(t)     - Transformations applied to channel data:
%           .data         - Index/indices of S.data entries to use
%           .S            - Settings structure passed to dot_transform
%                            (see dot_transform help)
%       .regress(r)       - Specification of nuisance regressor sets:
%           .transform    - Which transform outputs to include
%           .orth         - Whether to serially orthogonalise regressors (bool)
%           .save_path    - Path to save regressors
%           .save_name    - Base filename for saved regressors
%       .concatenate      - Boolean, if true concatenates sessions
%
% Outputs:
%   D                     - Updated data structure with references to saved
%                           multiregressor files in D.glm.multireg.sess
%   reg_pths              - Cell array of saved regressor file paths
%
% Notes:
%   - Each element of S.data defines a signal (e.g. HR, GSR).
%   - dot_transform is applied to signals as defined in S.transform.
%   - Each S.regress entry specifies how transforms are grouped and saved.
%   - Regressors are saved as .mat files with variables 'R' and 'names'.


settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    D               = genscript(S);
    return
end

try S.data{1}.chlabel;  catch, S.data{1}.chlabel  = '';      end
try S.transform;        catch, S.transform       = struct('data',1,'S',struct('method','none')); end
try S.regress;          catch, S.regress         = struct('transform',1,'orth',false,'save_path',[],'save_name',[]);end
try S.concatenate;      catch, S.concatenate     = false;     end

if settings_only
    D = gencode(S)';
    return
end

dot_banner('progress',mfilename)


% Load up data
%--------------------------------------------------------------------------
D        = dot_load(S);

% Collate data 
%--------------------------------------------------------------------------
DATA = {};
for d = 1:numel(S.data)

    dt          = S.data{d};
    fd          = fieldnames(dt)';

    if  ~any(ismember(fd,'chlabel'))
        error('You must specifiy a chlabel')
    end

    
    for s = 1:numel(D.Y)

        [Y,folds]   = dot_struct_unflat(D.Y(s),fd);

        str = []; 
        for e = 1:numel(fd)
            if e > 1
                str = [str 'x'];
            end
            str = [str S.data{d}.(fd{e}) ];
        end
      
        idx                 = find(strcmpi(folds,str));
        DATA{d,s}.y         = Y(idx).y;
        for c = 1:size(Y(idx).y,2)
            DATA{d,s}.ylabels{c}  = str;
        end
    end

end

% Transform data
%--------------------------------------------------------------------------
TRAN   = {};
nsess  = size(DATA,2);
for  t = 1:numel(S.transform)
    for s = 1:nsess

        % collapse data
        %--------------
        y = []; ylabels = {};
        for d = S.transform(t).data
            y        = [y DATA{d,s}.y];
            ylabels  = [ylabels DATA{d,s}.ylabels];
        end

        ylabels      = unique(ylabels);
        tlabels      = {};

        [x,xlabels]  = dot_transform(S.transform(t).S,y);

        for i = 1:numel(xlabels)
            tlabels{i} = [ylabels{1} '_' xlabels{i}];
        end
  

        TRAN{t,s}.x           = x;
        TRAN{t,s}.tlabels     = tlabels;

    end
end


% Save regressors
%--------------------------------------------------------------------------
Rcat = []; namescat = {};
for r = 1:numel(S.regress)
    for s = 1:nsess

        % Collate data
        %--------------
        x = []; rlabels = {};
        for p = S.regress(r).transform
            x       = [x TRAN{p,s}.x];
            rlabels = [rlabels TRAN{p,s}.tlabels];
        end

        % Append R label
        %---------------
        for i = 1:numel(rlabels)
            rlabels{i} = ['R_' rlabels{i}];
        end

        % Orthoganlise
        %--------------
        if S.regress(r).orth
            x = spm_orth(x);
        end

        % Compile
        %--------------
        R     = x;
        names = rlabels;

        if S.concatenate

            Rcat     = blkdiag(Rcat,R);
            for n = 1:numel(names)
                namescat{end+1} = sprintf('%s (session%02d)',names{n},s);
            end

        else
            % Save
            %--------------
            sname = fullfile(S.regress(r).save_path, ...
                [S.regress(r).save_name sprintf('_Session%02d',s) '.mat']);
            save(sname,'R','names')

            D.glm.multireg.sess{s} = sname;
        end

    end

    if S.concatenate
        % Save
        %--------------
        R       = Rcat;
        names   = namescat;
        sname   = fullfile(S.regress(r).save_path, ...
            [S.regress(r).save_name sprintf('_Session%02d',s) '.mat']);
        save(sname,'R','names')

        D.glm.multireg.sess{1} = sname;
    end

end

D               = dot_save(D,S);
dot_banner('complete',mfilename)

function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

idx = 1;

% HR block
%--------------------------------------------------------------------------
if contains(lower(mode),'-hr')
    D{end+1,1}  = ['S.data{'        num2str(idx) '}.modality          = ''phys'';'];
    % D{end+1,1}  = ['S.data{'        num2str(idx) '}.chtype            = ''HR'';'];
    D{end+1,1}  = ['S.data{'        num2str(idx) '}.chlabel           = ''HR'';'];
    D{end+1,1}  = ['S.transform('   num2str(idx) ').data         = ' num2str(idx) ';'];
    D{end+1,1}  = ['S.transform('   num2str(idx) ').S.method     = ''demean'';'];
    idx = idx + 1;
end

% GSR block
%--------------------------------------------------------------------------
if contains(lower(mode),'-gsr')
    D{end+1,1}  = ['S.data{'        num2str(idx) '}.modality          = ''phys'';'];
    % D{end+1,1}  = ['S.data{'        num2str(idx) '}.chtype            = ''GSR'';'];
    D{end+1,1}  = ['S.data{'        num2str(idx) '}.chlabel           = ''GSR'';'];
    D{end+1,1}  = ['S.transform('    num2str(idx) ').data        = ' num2str(idx) ';'];
    D{end+1,1}  = ['S.transform('    num2str(idx) ').S.method    = ''demean'';'];
    idx = idx + 1;
end

% Regressor specification and saving
%--------------------------------------------------------------------------
lastIdx = idx - 1;
D{end+1,1}  = ['S.regress(1).transform      = 1:' num2str(lastIdx) ';'];
D{end+1,1}  = 'S.regress(1).orth           = false;';
D{end+1,1}  = 'S.regress(1).save_path      = fullfile(SDirs{iS},''3_GLM'');';
D{end+1,1}  = 'S.regress(1).save_name      = ''multireg'';';
D{end+1,1}  = 'S.concatenate               = true;';
D{end+1,1}  = '';
D{end+1,1}  = 'D = dot_glm_first_regressor(S);';
