%% Load up Colin from atlasviewer
%--------------------------------------------------------------------------
[head.vertices, head.faces] = read_surf('headsurf.mesh');
[pial.vertices, pial.faces] = read_surf('pialsurf.mesh');
ref.channels.pos = dlmread("refpts.txt");
ref.channels.labels = readcell('refpts_labels.txt','Delimiter','\t');
if min(head.faces(:))==0, head.faces = head.faces + 1; end
if min(pial.faces(:))==0, pial.faces = pial.faces + 1; end

% Load AtlasViewer affines → voxel space
M_head = dlmread('headsurf2vol.txt'); % 4x4
M_pial = dlmread('pialsurf2vol.txt'); % 4x4
M_ref = dlmread('refpts2vol.txt');
M_vol2ras = dlmread('headvol2ras.txt'); % 4x4

A_head = M_vol2ras * M_head;
A_pial = M_vol2ras * M_pial;
A_ref = M_vol2ras * M_ref;

% Apply 4x4 to Nx3
head.vertices = apply_affine(head.vertices, A_head);
pial.vertices = apply_affine(pial.vertices, A_pial);
ref.channels.pos = apply_affine(ref.channels.pos, A_ref);

%% Load SPM canonical scalp mesh
g_scalp = gifti(fullfile(spm('dir'),'canonical','scalp_2562.surf.gii'));
spm_scalp.vertices = double(g_scalp.vertices);
spm_scalp.faces = double(g_scalp.faces);

%% Register Colin scalp to SPM canonical scalp
% Use Iterative Closest Point (ICP) or similar registration
% Here we'll use a rigid body transformation (rotation + translation + scaling)

% Option 1: Using MATLAB's built-in pcregrigid (Point Cloud Registration)
% Convert to point clouds
pc_colin = pointCloud(head.vertices);
pc_spm = pointCloud(spm_scalp.vertices);

% Perform rigid registration
[tform, movingReg] = pcregistericp(pc_colin, pc_spm, 'Metric', 'pointToPlane', ...
    'Extrapolate', true, 'MaxIterations', 100, 'Tolerance', [0.001, 0.0009]);

% Extract transformation matrix
T_scalp_registration = tform.T'; % Transpose to get standard 4x4 form

% Option 2: Manual affine registration (if you don't have Computer Vision Toolbox)
% This uses a simple scaling + translation approach
% Calculate centroids
centroid_colin = mean(head.vertices, 1);
centroid_spm = mean(spm_scalp.vertices, 1);

% Center both meshes
head_centered = head.vertices - centroid_colin;
spm_centered = spm_scalp.vertices - centroid_spm;

% Calculate scale factor (ratio of average distances from centroid)
scale_colin = mean(sqrt(sum(head_centered.^2, 2)));
scale_spm = mean(sqrt(sum(spm_centered.^2, 2)));
scale_factor = scale_spm / scale_colin;

% Create transformation matrix: scale + translation
T_scalp_registration = eye(4);
T_scalp_registration(1:3, 1:3) = scale_factor * eye(3); % scaling
T_scalp_registration(1:3, 4) = centroid_spm' - scale_factor * centroid_colin'; % translation

%% Apply transformation to Colin's meshes
% Apply to scalp
head_registered.vertices = apply_affine(head.vertices, T_scalp_registration);
head_registered.faces = head.faces;

% Apply to brain (using the same transformation)
pial_registered.vertices = apply_affine(pial.vertices, T_scalp_registration);
pial_registered.faces = pial.faces;

% Apply to reference points
ref_registered.channels.pos = apply_affine(ref.channels.pos, T_scalp_registration);
ref_registered.channels.labels = ref.channels.labels;

%% Visualize before and after
figure('Position', [100 100 1400 600]);

% Before registration
subplot(1,2,1)
hold on
dot_plot_mesh(pial, 'brain', 'facecolor', [0.8 0.8 0.8]);
dot_plot_mesh(head, 'scalp', 'alpha', 0.2, 'facecolor', [0.6 0.6 0.6]);
dot_plot_mesh(spm_scalp, 'scalp', 'alpha', 0.2, 'facecolor', 'r');
title('Before Registration');
legend('Colin Brain', 'Colin Scalp', 'SPM Scalp');
axis equal; view(3); rotate3d on;

% After registration
subplot(1,2,2)
hold on
dot_plot_mesh(pial_registered, 'brain', 'facecolor', [0.8 0.8 0.8]);
dot_plot_mesh(head_registered, 'scalp', 'alpha', 0.2, 'facecolor', [0.6 0.6 0.6]);
dot_plot_mesh(spm_scalp, 'scalp', 'alpha', 0.2, 'facecolor', 'r');
title('After Registration');
legend('Colin Brain (Registered)', 'Colin Scalp (Registered)', 'SPM Scalp');
axis equal; view(3); rotate3d on;

%% Calculate registration quality metrics
% Point-to-surface distance
distances = zeros(size(head_registered.vertices, 1), 1);
for i = 1:size(head_registered.vertices, 1)
    % Find closest point on SPM mesh
    dists = sqrt(sum((spm_scalp.vertices - head_registered.vertices(i,:)).^2, 2));
    distances(i) = min(dists);
end

fprintf('Registration Quality:\n');
fprintf('  Mean distance: %.3f mm\n', mean(distances));
fprintf('  Median distance: %.3f mm\n', median(distances));
fprintf('  Max distance: %.3f mm\n', max(distances));
fprintf('  Std distance: %.3f mm\n', std(distances));

%% Save registered meshes
% Save as .mat file
save('colin_registered_to_spm.mat', 'head_registered', 'pial_registered', ...
    'ref_registered', 'T_scalp_registration');

% Optionally save as mesh files (if you have write_surf function)
% write_surf(head_registered.vertices, head_registered.faces, 'headsurf_registered.mesh');
% write_surf(pial_registered.vertices, pial_registered.faces, 'pialsurf_registered.mesh');

g = gifti;
g.vertices = pial_registered.vertices;
g.faces = pial_registered.faces;

% Save as GIfTI file
save(g, fullfile('C:\Users\andre\Dropbox\Givaudan_GLMtraining\GivDot\brainmesh','pial.surf.gii'), 'Base64Binary');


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



