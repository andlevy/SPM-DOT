function D = dot_preproc_spatial_registration_nfri(S)
% dot_preproc_spatial_registration - Transform optode/channel positions to MNI space
%
% FORMAT: D = dot_preproc_spatial_registration(S)
%
% Input:
%   S                     - Settings structure with fields:
%       .optodes_path     - Path to optode location file (e.g., *_Optodes.csv)
%       .optodes_expr     - Expression to select optode file
%       .reference_path   - Path to reference anatomy file (e.g., T1.nii)
%       .reference_expr   - Expression to select reference file
%       .chconfig_path    - Path to channel configuration file
%       .chconfig_expr    - Expression to select channel config file
%       .save.path        - Directory to save the updated data
%       .save.name        - Filename for saving the modified structure
%       .save.prefix      - Optional prefix for output filename
%       .D.path           - Path to load the existing dot data structure
%       .D.expr           - Expression to identify the dot data file
%
% Output:edit 
%   D                     - Updated dot structure with:
%                             - MNI space channel/optode locations
%                             - 2D render projections
%
% Notes:
%   - Uses NFRI and SPM for spatial transformation.
%   - Requires positional input files from digitization.
%   - Projects all 3D positions to a standard rendered brain (ICBM152).


settings_only = false;
if ischar(S) && strcmp(S,'S')

    S               = [];
    settings_only   = true;

elseif ischar(S) && contains(S,'genscript')

    D               = genscript(S);
    return
end

try S.optodes_path;      catch, S.optodes_path      = ''; end
try S.optodes_expr;      catch, S.optodes_expr      = ''; end
try S.reference_path;    catch, S.reference_path    = ''; end
try S.reference_expr;    catch, S.reference_expr    = ''; end
try S.chconfig_path;     catch, S.chconfig_path     = ''; end
try S.chconfig_expr;     catch, S.chconfig_expr     = ''; end

if settings_only
    D = gencode(S)';
    return
end


dot_banner('progress',mfilename)
fprintf('--------------------------------------------------------- \n');
fprintf('Transform optode/channel positions from subject space to MNI space...\n');
fprintf('--------------------------------------------------------- \n');

D      = dot_load(S);

F      = cell(1,3);
F{1}   = spm_select('FPList',S.optodes_path,S.optodes_expr);
F{2}   = spm_select('FPList',S.reference_path,S.reference_expr);
F{3}   = spm_select('FPList',S.chconfig_path,S.chconfig_expr);
R      = spm_fnirs_read_pos(F);


noptd   = R.s.ns+R.d.nd;
indx_s  = 1:R.s.ns; indx_d = R.s.ns+1:noptd;
indx_ch = noptd+1:noptd+R.ch.nch;

fprintf('Completed. \n\n');
%--------------------------------------------------------------------------
if isfield(R.ch, 'xyzS') % subject space

    fprintf('Transform subject space to MNI space using NFRI software...\n');
    xyzS    = [R.s.xyzS R.d.xyzS R.ch.xyzS];
    xyzM    = nfri_mni_estimation_spm(R.fname.ref, xyzS');

    % save MNI coordinates in structure of R
    s{1} = 'H'; s{2} = 'C';
    for i = 1:2
        R.s.(sprintf('xyz%s', s{i}))  = xyzM.(sprintf('Other%s', s{i}))(indx_s,:)';
        R.d.(sprintf('xyz%s', s{i}))  = xyzM.(sprintf('Other%s', s{i}))(indx_d,:)';
        R.ch.(sprintf('xyz%s', s{i})) = xyzM.(sprintf('Other%s', s{i}))(indx_ch,:)';
    end

    xyzM = xyzM.OtherC';

    fprintf('Completed. \n\n');
else
    fprintf('Optode and channel positions in MNI space are identified. \n\n');
    xyzM = [R.s.xyzC R.d.xyzC R.ch.xyzC];
end

%--------------------------------------------------------------------------
% project MNI coordinates onto the rendered spm brain

fprintf('Project MNI coordinates onto the rendered brain...\n');
load('render_mni_icbm152.mat');
[xy] = spm_fnirs_xy_render(xyzM, rend);

% xy on the rendered brain
nv = size(xy, 2);
for i = 1:nv
    R.s.xy{i}       = xy{i}(:, indx_s);
    R.d.xy{i}       = xy{i}(:, indx_d);
    R.ch.xy{i}      = xy{i}(:, indx_ch);
    R.rend{i}.ren   = rend{i}.ren;
    R.rend{i}.xyz   = rend{i}.xyz;
end

for s = 1:numel(D.modalityinfo.nirs)

    D.modalityinfo.nirs(s).R    = R;
    D.Y(s).chloc                = R.ch.xyzH(:,D.Y(s).chnum);

end

D                        = dot_save(D,S,'r');

dot_banner('complete',mfilename)

function D = genscript(mode)


D = dot_pipeline_gen_init(mode);

if contains(mode,'-default')


    D{end+1,1} = 'S.reference_path = fullfile(SDirs{iS},''1_RAW'',''digitization'');';
    D{end+1,1} = 'S.reference_expr = [''^Sub'' SubID ''_References.csv''];';
    D{end+1,1} = 'S.optodes_path   = fullfile(SDirs{iS},''1_RAW'',''digitization'');';
    D{end+1,1} = 'S.optodes_expr   = [''^Sub'' SubID ''_Optodes.csv''];';
    D{end+1,1} = 'S.chconfig_path  = fullfile(SDirs{iS},''1_RAW'',''digitization'');';
    D{end+1,1} = 'S.chconfig_expr  = ''^ch_config.txt'';';

    D{end+1,1} = '';
    D{end+1,1} = 'D = dot_preproc_spatial_registration(S);';

else

    error('Genscript failed - requested mode not recognised')

end