function D = dot_glm_first_data(S)

% dot_glm_first_data - Collates and writes first-level GLM input data
%
% FORMAT: D = dot_glm_first_data(S)
%
% Inputs:
%   S                   - Settings structure with fields:
%       .D.path         - Path to input dataset(s) for GLM preparation
%       .D.expr         - Regular expression to match dataset files
%       .SubID          - Subject identifier (numeric or string)
%       .data           - Cell array of data specifications, each with fields:
%           .modality   - Data modality (e.g. 'nirs')
%           .chtype     - Channel type (e.g. 'hbo','hbr','cbsi')
%           .chdist     - Channel distance label (e.g. 'long','short')
%       .write          - Array of output specifications, with fields:
%           .data       - Indices into S.data specifying which to include
%           .format     - Output format ('gii','nii','mat','dat')
%           .save_path  - Directory to save scans for each session
%           .save_name  - Base name for scans (without extension/index)
%       .concatenate    - Boolean. If true, scans from multiple sessions
%                         are concatenated into a single GLM session.
%       .save.path      - Directory to save the final updated structure
%       .save.name      - Filename for saving the final updated structure
%       .save.prefix    - (optional) Prefix for save file
%
% Output:
%   D                   - Updated data structure with GLM input fields:
%       .glm.nScan      - Number of scans per session
%       .glm.RT         - Repetition time derived from data sampling rate
%       .glm.scan       - Struct containing file paths to written scans,
%                         organised by channel type and session
%
% Notes:
%   - Prepares multi-session NIRS/physio data for GLM analysis by collapsing
%     over specified channel groups and writing per-sample images/scans.
%   - Supports saving in 'gii','nii','mat','dat' formats (currently gii
%     implemented).
%   - Channel locations are projected onto a scalp surface mesh for image
%     generation using spherical spline interpolation (SPM functions).
%   - If S.concatenate == true, data across sessions are combined into a
%     single run for GLM input; otherwise, sessions are kept separate.
%
%   - If called with 'S', returns default settings only.
%   - If called with 'genscript', returns cell array of script lines
%     for batch generation.
%
% Example:
%   S.D.path             = fullfile(SDirs{iS},'3_GLM');
%   S.D.expr             = '^mmergedot_Sub.*.mat';
%   S.SubID              = SubID;
%   S.data{1}.modality   = 'nirs';
%   S.data{1}.chtype     = 'hbo';
%   S.data{1}.chdist     = 'long';
%   S.write(1).data      = 1;
%   S.write(1).format    = 'gii';
%   S.write(1).save_path = fullfile(SDirs{iS},'3_GLM','HBO','Scans');
%   S.write(1).save_name = 'hbo';
%   S.concatenate        = false;
%   D                    = dot_glm_first_data(S);

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    D               = genscript(S);
    return
end

try S.data;        catch, S.data{1}     = struct('modality','nirs','chtype','hbo','chdist','long');      end
try S.write;       catch, S.write{1}    = struct('data',1,'format','gii','save_path',[],'save_name',[]); end
try S.concatenate; catch, S.concatenate = false;   end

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
    fd          = fieldnames(dt);

    for s = 1:numel(D.Y)

        [Y,folds]   = dot_struct_unflat(D.Y(s),fd);

        str = [];
        for e = 1:numel(fd)
            if e > 1
                str = [str 'x'];
            end
            str = [str S.data{d}.(fd{e}) ];
        end

        idx                   = find(strcmpi(folds,str));
        DATA{d,s}.y           = Y(idx).y;
        DATA{d,s}.xyz         = Y(idx).chloc;
        DATA{d,s}.chbad       = Y(idx).chbad;
        DATA{d,s}.session     = s;
        DATA{d,s}.chtype      = dt.chtype;
        DATA{d,s}.rt          = Y(idx).time(2)-Y(idx).time(1);

        for c = 1:size(Y(idx).y,2)
            DATA{d,s}.chlabels{c}  = [str '(' sprintf('%04d',Y(idx).chnum(c)) ')'];
        end

    end
end

% Write data
%--------------------------------------------------------------------------
nsess      = size(DATA,2);
for w = 1:numel(S.write)

    for s = 1:nsess

        % collapse data
        %--------------
        y = []; chlabels = {}; xyz = []; chbad = [];

        for d = S.write(w).data

            y        = [y DATA{d,s}.y];
            chlabels = [chlabels DATA{d,s}.chlabels];
            xyz      = [xyz; DATA{d,s}.xyz];
            chbad    = logical([chbad; DATA{d,s}.chbad]);

        end

        % Remove bad data
        %------------------------------------------------------------------
        if any(chbad)
            y(:,chbad)        = [];
            chlabels(chbad)   = [];
            xyz(:,chbad)      = [];

        end

        y = y +1;

        % write
        %--------------
        save_path = fullfile(S.write(w).save_path,sprintf('Session%02d',s));

        if ~exist(save_path,'dir')
            mkdir(save_path)
        end

        switch S.write(w).format
            case 'mat'

            case 'dat'

            case 'gii'
 
                % Create scalp surface mesh
                %--------------------------------------------------------------
                fsurf   = 'scalp_2562.surf.gii';
                name    = fullfile(spm('Dir'), 'canonical', fsurf);
                scalp   = gifti(name);
                optodes    = D.modalityinfo.nirs.optodes_reg;


                % Map channels to vertices
                %==========================================================
                nvert               = size(scalp.vertices, 1);
                nsamp               = size(y,1);
                r                   = 20; % unit: mm
                xyz_ch              = xyz';%D.modalityinfo.nirs.R.ch.xyzH';
                nch                 = size(xyz_ch, 1);
                xyz_vch             = zeros(nch, 3);
                [vert_in, xyz_in]   = spm_fnirs_roivert(xyz_ch, r);

                for i = 1:nch
                    xyz_vch(i,:)    = spm_fnirs_vert_mindist(xyz_ch(i,:), scalp.vertices);
                end


                % Create tapered boundary mask
                %===========================================================
                dist_to_nearest = zeros(nvert, 1);
                for i = 1:nvert
                    dists = sqrt(sum(bsxfun(@minus, xyz_vch, scalp.vertices(i,:)).^2, 2));
                    dist_to_nearest(i) = min(dists);
                end

                % 2. Create distance-based mask
                max_dist        = r * 1.0;  % Don't extrapolate beyond interpolation radius
                valid_region    = dist_to_nearest <= max_dist;

                % 3. Create smooth tapering at boundaries
                taper_start                 = r * 0.7;  % Start tapering at 70% of radius
                taper_end                   = r * 1.0;    % Zero weight at 100% of radius
                taper_mask                  = ones(nvert, 1);
                taper_region                = dist_to_nearest > taper_start;
                taper_mask(taper_region)    = 1 - (dist_to_nearest(taper_region) - taper_start) / (taper_end - taper_start);
                taper_mask(taper_mask < 0)  = 0;
                taper_mask(~valid_region)   = 0;


                % Create interpolation operator (W)
                %==========================================================

                try
                    % Fixed RBF
                    %----------------------------------------------------------
                    FWHM_mm = 30;
                    [WY, W0, anchors, sigma_mm] = map_channels_to_surface_fixed_fwhm( ...
                        scalp, xyz_vch, y, FWHM_mm, vert_in, 3);
                catch
                    % SPM-fNIRS
                    %----------------------------------------------------------
                    W              = sphericalSplineInterpolate(xyz_vch',xyz_in',1e-5,4);
                    WY             = zeros(nvert, nsamp);
                    WY(vert_in, :) = W * (y');
                end

                % % Adaptive RBF
                % % ----------------------------------------------------------
                % [WY, W] = rbf_compact_surface(scalp, xyz_vch, y-1, 2, 15, 30, vert_in);

             

                % Elliptic based approach
                %----------------------------------------------------------
                % takes into account the geometry of the sources and
                % dectectors. Highly experimental but perha

                % [W, Vmask] = dot_inv_optode2scalp_elliptic(scalp, optodes);

                % % Soft normalisation
                % %-------------------------------------------------------
                % rs          = sum(W,2);
                % nz          = rs > 0;
                % WS          = W;
                % lambda      = 0.2;  % 0 = raw, 1 = row-norm
                % Wrow        = spdiags(1./rs(nz),0,nnz(nz),nnz(nz)) * W(nz,:);
                % WS(nz,:)    = (1-lambda)*W(nz,:) + lambda*Wrow;
                %
                % % Smooth
                % %-------------------------------------------------------
                % GL = spm_mesh_smooth(scalp);
                % WS = spm_mesh_smooth(GL,WS,6);
                %
                % % Apply to data
                % %-------------------------------------------------------
                % W  = WS;
                % WY = W*y';



                WY = WY .* repmat(taper_mask, 1, nsamp);




                % figure
                % dot_plot_mesh(scalp, sum(WY, 2))
                % dot_plot_optodes(scalp, optodes,'channels')
                % colormap('turbo')
                % colorbar


                [~,sub_name]    = fileparts(D.save.name);

                scans           = {};
                nScans          = size(WY,2);
                for i = 1:nScans  
                    % 
                    % 
                    % F        = scatteredInterpolant(xm, ym, zm, y(i,:)', 'natural', 'linear');  % method, extrap
                    % Y        = F(Xq, Yq, Zq);
                    % Y(~mask) = 0;
                    % Y        = spm_mesh_smooth(GL, Y, smooth);
                    % Y(~mask) = 0;

                    fname                       = fullfile(save_path,...
                        sprintf('%s_%s_%06d.gii',sub_name,S.write(w).save_name,i));
                    
                    g                           = gifti;
                    g.cdata                     = single(spm_vec(WY(:,i)));
                    g.private.metadata(1).name  = 'SurfaceID';
                    g.private.metadata(1).value = name;

                    save(g, fname, 'ExternalFileBinary');
                    scans{end+1,1} = fname;

                    if i == 1
                        fprintf('Writing %s(session %i) scans: %05d/%05d', ...
                            upper(S.write(w).save_name),s,i, nScans);
                    else
                        fprintf(repmat('\b',1,11))
                        fprintf('%05d/%05d',i,nScans)
                    end

                    if i == nScans
                        fprintf('\n')
                    end


                end


            case 'nii'

        end

        if w == 1

            D.glm.nScan(s)      = numel(scans);
            D.glm.RT            = DATA{d,s}.rt;
            D.glm.concatenate   = S.concatenate;
            try
                D.glm.save_path     = S.save.path;
            end

        end

        if S.concatenate

            if s == 1
                D.glm.scan.(DATA{d,s}.chtype).sess{1} = scans;
            else
                D.glm.scan.(DATA{d,s}.chtype).sess{1} = [
                    D.glm.scan.(DATA{d,s}.chtype).sess{1}
                    scans];
            end

        else

            D.glm.scan.(DATA{d,s}.chtype).sess{s} = scans;

        end

    end
end

D                   = dot_save(D,S);
dot_banner('complete',mfilename)

function s = scalp_taper_mask(scalp, xyz_vch, r_in, r_out)
% s : [nVert x 1] in [0,1], 1 inside r_in of any channel (geodesic), 0 outside r_out, cosine ramp between.
% scalp.vertices : [nVert x 3] (mm), scalp.faces : [nFace x 3]
% xyz_vch        : [nCh x 3] channel locations projected to scalp surface (mm)
% r_in, r_out    : inner/outer geodesic radii (mm), with 0 < r_in < r_out

V = scalp.vertices; F = scalp.faces;

% anchor vertex for each channel (nearest surface vertex)
nCh = size(xyz_vch,1);
anch = zeros(nCh,1);
for k = 1:nCh
    [~,anch(k)] = min(vecnorm(V - xyz_vch(k,:),2,2));
end
anch = unique(anch);  % remove duplicates

% build edge-weighted graph (edge length = geodesic step)
E = [F(:,[1 2]); F(:,[2 3]); F(:,[3 1])];
E = unique(sort(E,2),'rows');
w = vecnorm(V(E(:,1),:) - V(E(:,2),:),2,2);
G = graph(E(:,1), E(:,2), w);

% multi-source shortest paths; take min over anchors
D = distances(G, anch);          % [numAnch x nVert]
d = min(D, [], 1)';              % [nVert x 1] geodesic distance (mm)

% cosine ramp: 1 → 0 from r_in to r_out
s = zeros(size(d));
inside  = d <= r_in;
middle  = d > r_in & d < r_out;
s(inside) = 1;
s(middle) = 0.5 + 0.5*cos(pi*(d(middle)-r_in)/(r_out - r_in));
% outside stays 0



function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

if contains(mode,'-default')

        D{end+1,1}  = 'S.data{1}.modality      = ''nirs'';';
        D{end+1,1}  = 'S.data{1}.chtype        = ''hbo'';';
        D{end+1,1}  = 'S.data{1}.chdist        = ''long'';';
        D{end+1,1}  = 'S.data{2}.modality      = ''nirs'';';
        D{end+1,1}  = 'S.data{2}.chtype        = ''hbr'';';
        D{end+1,1}  = 'S.data{2}.chdist        = ''long'';';
        D{end+1,1}  = 'S.data{3}.modality      = ''nirs'';';
        D{end+1,1}  = 'S.data{3}.chtype        = ''cbsi'';';
        D{end+1,1}  = 'S.data{3}.chdist        = ''long'';';
        D{end+1,1}  = 'S.write(1).data         = 1;';
        D{end+1,1}  = 'S.write(1).format       = ''gii'';';
        D{end+1,1}  = 'S.write(1).save_path    = fullfile(SDirs{iS},''3_GLM'',''HBO'',''Scans'');';
        D{end+1,1}  = 'S.write(1).save_name    = ''hbo'';';
        D{end+1,1}  = 'S.write(2).data         = 2;';
        D{end+1,1}  = 'S.write(2).format       = ''gii'';';
        D{end+1,1}  = 'S.write(2).save_path    = fullfile(SDirs{iS},''3_GLM'',''HBR'',''Scans'');';
        D{end+1,1}  = 'S.write(2).save_name    = ''hbr'';';
        D{end+1,1}  = 'S.write(3).data         = 3;';
        D{end+1,1}  = 'S.write(3).format       = ''gii'';';
        D{end+1,1}  = 'S.write(3).save_path    = fullfile(SDirs{iS},''3_GLM'',''CBSI'',''Scans'');';
        D{end+1,1}  = 'S.write(3).save_name    = ''cbsi'';';
        D{end+1,1}  = 'S.concatenate           = true;';

end
D{end+1,1}   = '';
D{end+1,1}   = 'D = dot_glm_first_data(S);';
