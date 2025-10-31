

%% Load up Colin from atlasviewer
%--------------------------------------------------------------------------
[head.vertices, head.faces]  = read_surf('headsurf.mesh');
[pial.vertices, pial.faces]  = read_surf('pialsurf.mesh');
ref.channels.pos                      = dlmread("refpts.txt");
ref.channels.labels                   = readcell('refpts_labels.txt','Delimiter','\t');

if min(head.faces(:))==0, head.faces = head.faces + 1; end
if min(pial.faces(:))==0, pial.faces = pial.faces + 1; end

% Load AtlasViewer affines → voxel space
M_head          = dlmread('headsurf2vol.txt');   % 4x4
M_pial          = dlmread('pialsurf2vol.txt');   % 4x4
M_ref           = dlmread('refpts2vol.txt');
M_vol2ras       = dlmread('headvol2ras.txt');    % 4x4

A_head          = M_vol2ras * M_head;
A_pial          = M_vol2ras * M_pial;
A_ref           = M_vol2ras * M_ref;

% Apply 4x4 to Nx3
head.vertices       = apply_affine(head.vertices, A_head);
pial.vertices       = apply_affine(pial.vertices, A_pial);
ref.channels.pos             = apply_affine(ref.channels.pos, A_ref);

%% Load SPM canonical scalp mesh
g_scalp            = gifti(fullfile(spm('dir'),'canonical','scalp_2562.surf.gii'));
spm_scalp.vertices = double(g_scalp.vertices);
spm_scalp.faces    = double(g_scalp.faces);


%%
% Visualise
figure; 
subplot(1,2,1)
hold on
dot_plot_mesh(pial, 'brain');
dot_plot_mesh(head, 'scalp','alpha',.2);
dot_plot_mesh(spm_scalp, 'scalp','alpha',.2,'facecolor','r');






% dot_plot_optodes(head,ref,'channels')


% headmodel          = ft_read_headmodel('standard_bem.mat');
% scalp.vertices     = headmodel.bnd(1).pos;
% scalp.faces        = headmodel.bnd(1).tri;
% 
% csf.vertices       = headmodel.bnd(2).pos;
% csf.faces          = headmodel.bnd(2).tri;
% 
% gm.vertices        = headmodel.bnd(3).pos;
% gm.faces           = headmodel.bnd(3).tri;
% % Brain surface projection
% S = load(fullfile('projVoltoMesh_brain.mat'));   % has S.mapMesh2Vox and S.pial
% vol = single(vol);                                     % 256×256×256 for Colin
% idx = uint32(S.mapMesh2Vox);                           % [Nvert × K] voxel indices
% 
% % Simple unweighted mean over the K voxels per vertex
% vals = mean(vol(idx), 2, 'omitnan');                   % [Nvert × 1]
% 
% % Visualise
% figure; hold on
% dot_plot_mesh(pial, 'brain');
% 
% dot_plot_mesh(pialsens, vals, 'Lighting','none', 'Colormap', hot, 'CLim',[min(vals) max(vals)]);
% colorbar
% 
% 
% 
% [V] = load_vox('headvol.vox');          % same folder as sidecars
% V = V.img;
% dims = size(V);
% 
% % Show three orthogonal mid slices without toolboxes
% ix = round(dims(1)/2); iy = round(dims(2)/2); iz = round(dims(3)/2);
% figure; colormap gray
% subplot(1,3,1); imagesc(squeeze(V(ix,:,:))'); axis image off; title('sagittal'); set(gca,'YDir','normal')
% subplot(1,3,2); imagesc(squeeze(V(:,iy,:))'); axis image off; title('coronal');  set(gca,'YDir','normal')
% subplot(1,3,3); imagesc(squeeze(V(:,:,iz))'); axis image off; title('axial');    set(gca,'YDir','normal')
% 
% 
% [pialsens.vertices, pialsens.faces]  = read_surf('pialsurf_sensitivity.mesh');
% 
% 
% ref.pos                      = dlmread("refpts.txt");
% ref.labels                   = readcell('refpts_labels.txt','Delimiter','\t');
% 
% % FreeSurfer surfaces use 0-based indices. Convert to MATLAB 1-based.
% if min(head.faces(:))==0, head.faces = head.faces + 1; end
% if min(pial.faces(:))==0, pial.faces = pial.faces + 1; end
% if min(pialsens.faces(:))==0, pialsens.faces = pialsens.faces + 1; end
% Load AtlasViewer affines → voxel space
% M_head          = dlmread('headsurf2vol.txt');   % 4x4
% M_pial          = dlmread('pialsurf2vol.txt');   % 4x4
% M_ref           = dlmread('refpts2vol.txt');
% M_vol2ras       = dlmread('headvol2ras.txt');    % 4x4
% 
% A_head          = M_vol2ras * M_head;
% A_pial          = M_vol2ras * M_pial;
% A_ref           = M_vol2ras * M_ref;
% 
% % Apply 4x4 to Nx3
% head.vertices       = apply_affine(head.vertices, A_head);
% pial.vertices       = apply_affine(pial.vertices, A_pial);
% ref.pos             = apply_affine(ref.pos, A_ref);

% ref.pos = srcpos;
% ref.pos             = apply_affine(double(ref.pos), A_ref);
% brain               = mesh;
% brain.vertices       = apply_affine(brain.vertices, A_head);

% figure
% hold on
% dot_plot_mesh(head,'scalp')
% % dot_plot_optodes(head,ref,'references')
% dot_plot_optodes(head,ref,'references')

% 
% ch = 200;
% int = rescale(squeeze(intensities(ch,:,1))',0,1);
% int(int<.1) = nan;
% opt.pos = ref.pos(ch,:);
% figure
% hold on
% dot_plot_mesh(pialsens,'brain');
% dot_plot_mesh(pial,'brain');
% dot_plot_mesh(brain, int, 'CLim',[0 1], 'Colormap', hot, 'Lighting','none', 'Offset',0.25);
% dot_plot_optodes(brain,opt)
% 
% %% Load SPM canonical scalp mesh
% g_scalp            = gifti(fullfile(spm('dir'),'canonical','scalp_2562.surf.gii'));
% spm_scalp.vertices = double(g_scalp.vertices);
% spm_scalp.faces    = double(g_scalp.faces);
% 
% headmodel          = ft_read_headmodel('standard_bem.mat');
% scalp.vertices     = headmodel.bnd(1).pos;
% scalp.faces        = headmodel.bnd(1).tri;
% 
% csf.vertices       = headmodel.bnd(2).pos;
% csf.faces          = headmodel.bnd(2).tri;
% 
% gm.vertices        = headmodel.bnd(3).pos;
% gm.faces           = headmodel.bnd(3).tri;
% 
% % Save scalp
% g = gifti;
% g.vertices = scalp.vertices;
% g.faces    = scalp.faces;
% save(g, 'scalp.surf.gii');
% 
% % Save CSF
% g = gifti;
% g.vertices = csf.vertices;
% g.faces    = csf.faces;
% save(g, 'csf.surf.gii');
% 
% % Save GM
% g = gifti;
% g.vertices = gm.vertices;
% g.faces    = gm.faces;
% save(g, 'gm.surf.gii');
% 
% 
% figure('Color','w'); hold on;
% subplot(1,2,1)
% hold on
% ts(scalp, 1,[1 1 1]);   % translucent pial
% ts(spm_scalp,.1,[1 .2 .2])
% 
% subplot(1,2,2)
% hold on
% ts(scalp, .1,[0 0 0]);   % translucent pial
% ts(csf, .2,[1 0 0]);   % translucent pial
% ts(gm, 1,[1 1 1]);   % translucent pial
% % axis equal vis3d off; camlight head; material dull;
% title('AtlasViewer Colin surfaces: scalp and pial')



% %% --- overlay a thresholded T-map on top of the existing plot ---
% tfile   = 'SPMT_0003.gii';   % change if needed
% tthr    = 1.8;               % T threshold (set [] to show all)
% posonly = true;             % set true to keep only positive t; false = two-sided
% 
% gt = gifti(tfile);
% 
% % Decide which geometry to use
% if isfield(gt,'vertices') && ~isempty(gt.vertices) && isfield(gt,'faces') && ~isempty(gt.faces)
%     Vt = double(gt.vertices); Ft = double(gt.faces);
%     T  = double(gt.cdata(:));
% else
%     T = double(gt.cdata(:));
%     if numel(T)==size(spm_scalp.vertices,1)
%         Vt = spm_scalp.vertices; Ft = spm_scalp.faces;   % texture matches SPM scalp
%     elseif numel(T)==size(head.vertices,1)
%         Vt = head.vertices;      Ft = head.faces;        % texture matches AV scalp
%     else
%         warning('SPMT_0002.gii cdata length (%d) does not match known meshes.', numel(T));
%         Vt = spm_scalp.vertices; Ft = spm_scalp.faces;   % fallback: draw anyway
%         T  = nan(size(Vt,1),1);
%     end
% end
% 
% % Threshold mask
% if isempty(tthr)
%     msk = ~isnan(T);
% else
%     if posonly
%         msk = ~isnan(T) & (T >= tthr);
%     else
%         msk = ~isnan(T) & (abs(T) >= tthr);
%     end
% end
% 
% % Prepare per-vertex colour/alpha
% C = T;               % colour data
% C(~msk) = NaN;       % NaN vertices will be fully transparent
% A = ones(size(C));   % alpha per vertex
% A(~msk) = 0;
% 
% % Overlay
% figure('Color','w'); hold on;
% ts(spm_scalp,1,brighten([.6 .4 .5],.5))
% hT = trisurf(Ft, Vt(:,1), Vt(:,2), Vt(:,3), C, ...
%     'EdgeColor','none', ...
%     'FaceColor','interp', ...
%     'FaceAlpha','interp',...
%     'AlphaDataMapping','none', ...
%     'FaceVertexAlphaData',A);
% 
% colormap(hot);               % choose your map
% cb = colorbar; ylabel(cb,'t'); % colourbar label
% if ~isempty(tthr)
%     caxis([ tthr max(abs(C(~isnan(C)))) ]); % symmetric for two-sided
% end
% 
% 
% 
% %% Load T-map on scalp mesh (source)
% tfile = 'SPMT_0003.gii';
% gt    = gifti(tfile);
% T_scalp = double(gt.cdata(:));
% 
% if numel(T_scalp) ~= size(spm_scalp.vertices,1)
%     error('T-map length does not match scalp mesh');
% end
% 
% %% Interpolate scalp values onto GM vertices
% % Replicating the griddata use in spm_eeg_convert2images
% T_gm = griddata(spm_scalp.vertices(:,1), spm_scalp.vertices(:,2), spm_scalp.vertices(:,3), ...
%                 T_scalp, ...
%                 gm.vertices(:,1), gm.vertices(:,2), gm.vertices(:,3), ...
%                 'natural');
% 
% %% Rescale GM values to preserve scalp T range
% min_scalp   = min(T_scalp(:), [], 'omitnan');
% max_scalp   = max(T_scalp(:), [], 'omitnan');
% min_gm      = min(T_gm(:),    [], 'omitnan');
% max_gm      = max(T_gm(:),    [], 'omitnan');
% 
% % Min–max rescaling
% T_gm = (T_gm - min_gm) ./ (max_gm - min_gm);         % → [0,1]
% T_gm = T_gm * (max_scalp - min_scalp) + min_scalp;
% 
% %% Threshold
% tthr    = 3;
% posonly = true;
% if isempty(tthr)
%     msk = ~isnan(T_gm);
% else
%     if posonly
%         msk = ~isnan(T_gm) & (T_gm >= tthr);
%     else
%         msk = ~isnan(T_gm) & (abs(T_gm) >= tthr);
%     end
% end
% 
% %% Plot
% C = T_gm;   C(~msk) = NaN;
% A = ones(size(C)); A(~msk) = 0;
% 
% figure('Color','w'); hold on;
% ts(gm,1,[.5 .5 .5]);  % base GM mesh
% trisurf(gm.faces, gm.vertices(:,1), gm.vertices(:,2), gm.vertices(:,3), C, ...
%     'EdgeColor','none','FaceColor','interp', ...
%     'FaceAlpha','interp','AlphaDataMapping','none', ...
%     'FaceVertexAlphaData',A);
% 
% colormap(hot);
% cb = colorbar; ylabel(cb,'t');
% if ~isempty(tthr)
%     caxis([tthr max(abs(C(~isnan(C))))]);
% end
% axis equal off; camlight; material dull;
% title('Thresholded T contrast on GM mesh');





%% ------- helpers -------
function Vw = apply_affine(V, T)
    Vw = (T * [V, ones(size(V,1),1)]').';
    Vw = Vw(:,1:3);
end

function ts(mesh, fa,ca)
% Quick trisurf wrapper
trisurf(mesh.faces, mesh.vertices(:,1), mesh.vertices(:,2), mesh.vertices(:,3), ...
        'FaceAlpha', fa, 'EdgeColor','none','FaceColor',ca);
axis equal vis3d off; camlight head; material dull;
end


function [vertex_coords, faces] = read_surf(fname)

%
% [vertex_coords, faces] = read_surf(fname)
% reads a the vertex coordinates and face lists from a surface file
% note that reading the faces from a quad file can take a very long
% time due to the goofy format that they are stored in. If the faces
% output variable is not specified, they will not be read so it 
% should execute pretty quickly.
%


%fid = fopen(fname, 'r') ;
%nvertices = fscanf(fid, '%d', 1);
%all = fscanf(fid, '%d %f %f %f %f\n', [5, nvertices]) ;
%curv = all(5, :)' ;

% open it as a big-endian file


%QUAD_FILE_MAGIC_NUMBER =  (-1 & 0x00ffffff) ;
%NEW_QUAD_FILE_MAGIC_NUMBER =  (-3 & 0x00ffffff) ;

TRIANGLE_FILE_MAGIC_NUMBER =  16777214 ;
QUAD_FILE_MAGIC_NUMBER =  16777215 ;

fid = fopen(fname, 'rb', 'b') ;
if (fid < 0)
  str = sprintf('could not open curvature file %s.', fname) ;
  error(str) ;
end
magic = fread3(fid) ;

if(magic == QUAD_FILE_MAGIC_NUMBER)
  vnum = fread3(fid) ;
  fnum = fread3(fid) ;
  vertex_coords = fread(fid, vnum*3, 'int16') ./ 100 ; 
  if (nargout > 1)
    for i=1:fnum
      for n=1:4
	faces(i,n) = fread3(fid) ;
      end
    end
  end
elseif (magic == TRIANGLE_FILE_MAGIC_NUMBER)
  fgets(fid) ;
  fgets(fid) ;
  vnum = fread(fid, 1, 'int32') ;
  fnum = fread(fid, 1, 'int32') ;
  vertex_coords = fread(fid, vnum*3, 'float32') ; 
  faces = fread(fid, fnum*3, 'int32') ;
  faces = reshape(faces, 3, fnum)' ;
end

vertex_coords = reshape(vertex_coords, 3, vnum)' ;
fclose(fid) ;
end
%------------------------------------------------------------------
function [retval] = fread3(fid)

% [retval] = fread3(fid)
% read a 3 byte integer out of a file

b1 = fread(fid, 1, 'uchar') ;
b2 = fread(fid, 1, 'uchar') ;
b3 = fread(fid, 1, 'uchar') ;
retval = bitshift(b1, 16) + bitshift(b2,8) + b3 ;
end

function [V, info] = load_headvox(voxPath, varargin)
% LOAD_HEADVOX  Load AtlasViewer style headvol.vox
%
% Required files next to voxPath:
%   headvol_dims.txt      Nx Ny Nz [dx dy dz]
%   headvol2ras.txt       4x4 voxel-to-RAS affine (optional)
%   headvol_tiss_type.txt label legend (optional)
%
% Name–value overrides:
%   'Dims'      []      set [Nx Ny Nz] if no dims file
%   'Spacing'   []      set [dx dy dz] mm
%   'Datatype'  ''      one of {'uint8','uint16','single',...}
%   'Endian'    'ieee-le' or 'ieee-be'
%
% Returns
%   V      3D array [Nx Ny Nz]
%   info   struct with fields: dims, spacing, vox2ras, datatype, endian,
%          path, tiss_map (if available)

% defaults
p = inputParser;
p.addParameter('Dims',     [], @(x)isnumeric(x) && numel(x)==3);
p.addParameter('Spacing',  [], @(x)isnumeric(x) && any(numel(x)==[0 3]));
p.addParameter('Datatype', '', @(x)ischar(x) || isstring(x));
p.addParameter('Endian',   'ieee-le', @(x)ischar(x) || isstring(x));
p.parse(varargin{:});
P = p.Results;

[folder, base, ext] = fileparts(voxPath);
if isempty(ext)
    voxPath = fullfile(folder,[base '.vox']);
end

% if only .gz exists, decompress to temp
if ~exist(voxPath,'file')
    gz = [voxPath '.gz'];
    if exist(gz,'file')
        tmpdir = tempname; mkdir(tmpdir);
        gunzip(gz, tmpdir);
        voxPath = fullfile(tmpdir, [base '.vox']);
        c = onCleanup(@() cleanupTmp(tmpdir)); %#ok<NASGU>
    else
        error('File not found: %s or %s', voxPath, gz);
    end
end

% sidecars
dimsFile = fullfile(folder,'headvol_dims.txt');
vox2rasFile = fullfile(folder,'headvol2ras.txt');
tissFile = fullfile(folder,'headvol_tiss_type.txt');

% dimensions and spacing
if ~isempty(P.Dims)
    dims = double(P.Dims(:))';
    spacing = [];
    if ~isempty(P.Spacing), spacing = double(P.Spacing(:))'; end
elseif exist(dimsFile,'file')
    a = readmatrix(dimsFile); a = a(:)';
    assert(numel(a) >= 3, 'headvol_dims.txt must start with Nx Ny Nz');
    dims = a(1:3);
    spacing = [];
    if numel(a) >= 6, spacing = a(4:6); end
else
    error('Missing headvol_dims.txt and Dims not provided');
end
Nx = dims(1); Ny = dims(2); Nz = dims(3);
if isempty(spacing)
    spacing = [1 1 1];
end

% determine datatype from file size if not supplied
d = dir(voxPath);
nvox = double(Nx)*double(Ny)*double(Nz);
bpp  = d.bytes / nvox;  % bytes per voxel
datatype = char(P.Datatype);
if isempty(datatype)
    switch bpp
        case 1, datatype = 'uint8';
        case 2, datatype = 'uint16';
        case 4, datatype = 'single';
        otherwise
            error('Cannot infer datatype. Bytes per voxel = %.4g', bpp);
    end
end

% read raw
fid = fopen(voxPath,'r', P.Endian);
assert(fid>0, 'Failed to open %s', voxPath);
V = fread(fid, nvox, ['*' datatype]);
fclose(fid);
assert(numel(V)==nvox, 'Read %d voxels, expected %d', numel(V), nvox);
V = reshape(V, [Nx Ny Nz]);   % fastest index is x

% vox2ras
vox2ras = eye(4);
if exist(vox2rasFile,'file')
    M = readmatrix(vox2rasFile);
    if isequal(size(M),[4 4]), vox2ras = M; end
end

% tissue legend
tiss_map = [];
if exist(tissFile,'file')
    % expect two columns: label int then name
    T = readtable(tissFile, 'ReadVariableNames', false, 'Delimiter','\t');
    % robust fallback if only whitespace
    if width(T) == 1
        C = readcell(tissFile, 'Delimiter','\t');
        T = cell2table(C);
    end
    tiss_map = T;
end

% pack info
info = struct('dims',dims,'spacing',spacing,'vox2ras',vox2ras, ...
              'datatype',datatype,'endian',P.Endian,'path',voxPath, ...
              'tiss_map',tiss_map);
end

function cleanupTmp(d)
    if exist(d,'dir'), try rmdir(d,'s'); catch, end, end
end



