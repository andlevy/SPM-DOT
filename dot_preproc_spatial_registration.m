function D = dot_preproc_spatial_registration(S)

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

D      = dot_load(S);
scalp  = gifti(fullfile(spm('dir'),'canonical','scalp_2562.surf.gii'));

F      = cell(1,3);
F{1}   = spm_select('FPList',S.optodes_path,S.optodes_expr);
F{2}   = spm_select('FPList',S.reference_path,S.reference_expr);
F{3}   = spm_select('FPList',S.chconfig_path,S.chconfig_expr);
R      = spm_fnirs_read_pos(F);

fid    = readtable(F{2});
pos    = [fid.x fid.y fid.z];

lab    = fid.References;
lab    = lab(all(~isnan(pos),2));
pos    = pos(all(~isnan(pos),2),:);

% Mapping: old → new
old = {'NzHS','IzHS','ARHS','ALHS','CzHS'};
new = {'nas','ini','rpa','lpa','cz'};

% Apply mapping
for i = 1:numel(old)
    lab(strcmp(lab, old{i})) = new(i);
end

% Compile optode positions and labels
%--------------------------------------------------------------------------
optodes.fiducials.pos     = pos;
optodes.fiducials.labels  = lab;
optodes.sources.pos       = R.s.xyzS';
optodes.sources.labels    = R.s.label;
optodes.detectors.pos     = R.d.xyzS';
optodes.detectors.labels  = R.d.label;
optodes.channels.pos      = R.ch.xyzS';
optodes.channels.labels   = R.ch.label;
optodes.probe             = R.ch_sd;

% SPM target fiducials
%--------------------------------------------------------------------------
spmfid.fiducials.pos  = [
    1  85 -41
    -83 -20 -65
    83 -20 -65];
spmfid.fiducials.labels = {'nas','lpa','rpa'};

figure
hold on
dot_plot_mesh(scalp,'scalp','alpha',.2,'edgealpha',.1);
dot_plot_optodes(scalp,optodes,'all','SnapToSurface',false,'facecol',[.5 .5 .5]);
dot_plot_optodes(scalp,spmfid,'fiducials','SnapToSurface',false);

[sel1, sel2]         = spm_match_str(spmfid.fiducials.labels, optodes.fiducials.labels);
targetfid.fid.pnt    = spmfid.fiducials.pos(sel1, :);
targetfid.fid.label  = spmfid.fiducials.labels(sel1);
sourcefid.fid.pnt    = optodes.fiducials.pos(sel2, :);
sourcefid.fid.label  = optodes.fiducials.labels(sel2);
sourcefid.pnt        = [optodes.fiducials.pos;optodes.sources.pos;optodes.detectors.pos];


M1                    = spm_eeg_inv_rigidreg(targetfid.fid.pnt', sourcefid.fid.pnt');
sourcefid             = ft_transform_geometry(M1, sourcefid);

headshape = double(sourcefid.pnt);
scalpvert = double(scalp.vertices);

Fmri = [];
Fhsp = [];
aff  = 1;
% nearest point registration
%----------------------------------------------------------------------
M     = spm_eeg_inv_icp(scalpvert',headshape',targetfid.fid.pnt',sourcefid.fid.pnt',Fmri,Fhsp,aff);
M1    = M*M1;

optodes_reg = dot_inv_transform_optodes(M1, optodes);
dot_plot_optodes(scalp,optodes_reg,'all','SnapToSurface',false,'facecol',[1 .5 .5]);


% store and save
%--------------------------------------------------------------------------
for s = 1:numel(D.modalityinfo.nirs)

    D.modalityinfo.nirs(s).R            = R;
    D.modalityinfo.nirs(s).optodes      = optodes;
    D.modalityinfo.nirs(s).optodes_reg  = optodes_reg;
    D.Y(s).chloc                        = optodes_reg.channels.pos(D.Y(s).chnum,:)';

end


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

