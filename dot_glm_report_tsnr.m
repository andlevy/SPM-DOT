function G = dot_glm_report_tsnr(S)

G = [];

% Load up SPM
%--------------------------------------------------------------------------
SPM = dot_load(S.spm);

% Load up volumes
%--------------------------------------------------------------------------
V = SPM.Vtsnr;

% Load up data
%--------------------------------------------------------------------------
Y                           = spm_data_read(V);

% Load up surface
%--------------------------------------------------------------------------
surf_path                   = fullfile(spm('dir'),'canonical','scalp_2562.surf.gii');
surf                        = gifti(surf_path);

surf_base                   = export(surf,'patch');
surf_base.EdgeColor         = 'none';
surf_base.FaceColor         = [.5 .5 .5];

surf_data                   = export(surf,'patch');
surf_data.FaceColor         = 'interp'; % interpolated shading
surf_data.EdgeColor         = 'none';


% Surface images
%==========================================================================
if strcmpi(S.graphic,'surface') || strcmpi(S.graphic,'all')

    [v,i]   = sort(max(Y),'descend');
    max_i   = i(1:3);
    nm      = length(max_i);
    figure('Units','normalized','Position',[.1 .1 .3 .8])
    clims = [min(Y(:,max_i),[],'all') max(Y(:,max_i),[],'all')];

    for m = 1:nm

        % Assign colour data
        surf_data.FaceVertexCData = Y(:,max_i(m));

        if m == 1
            % Find the peak and define camera views
            [~, peakIdx]    = max(Y(:,max_i(m)));
            peakVertex      = surf_data.vertices(peakIdx, :);

            % View 1: diagonal/off-angle
            offset1 = [100, -100, 100];
            camPos1 = peakVertex + offset1;

            % View 2: perpendicular (orthogonal to first)
            v1      = offset1 / norm(offset1);
            up      = [0 0 1];  % Z-up
            v2      = cross(v1, up);
            offset2 = v2 * norm(offset1);
            camPos2 = peakVertex + offset2;
        end

        % ---- View 1 ----
        subplot(nm,2,(m-1)*2+1)
        hold on
        b1 = patch(surf_base);
        d1 = patch(surf_data);
        clim(clims)
        colormap hot
        axis equal off
        campos(camPos1);
        camtarget(peakVertex);
        camup([0 0 1]);
        lighting gouraud
        material dull


        % ---- View 2 ----
        subplot(nm,2,(m-1)*2+2)
        hold on
        b2 = patch(surf_base);
        d2 = patch(surf_data);
        clim(clims)
        colormap hot
        axis equal off
        campos(camPos2);
        camtarget(peakVertex);
        camup([0 0 1]);
        lighting gouraud
        material dull

    end
    drawnow
end


% Create MIP volumes
%==========================================================================
if strcmpi(S.graphic,'mip') || strcmpi(S.graphic,'all')

    V                     = double(surf.vertices);
    F                     = double(surf.faces);
    minV                  = min(V);
    maxV                  = max(V);
    V_shifted             = V - minV;

    I                     = struct();
    I.volSize             = [4 4 4];
    I.samplesPerTriangle  = 10;    % number of points to sample per triangle
    I.sigma               = 1;     % Gaussian spread factor (in voxel units)
    I.volDims             = double(ceil((maxV - minV) ./ I.volSize));


    % Create outline of glass scalp
    %--------------------------------------------------------------------------
    V_vox               = floor(V_shifted ./ I.volSize) + 1;
    Vxy                 = V_vox(:, 1:2);
    Vxz                 = V_vox(:, [1 3]);
    Vyz                 = V_vox(:, 2:3);
    k_xy                = convhull(Vxy(:,1), Vxy(:,2));
    k_xz                = convhull(Vxz(:,1), Vxz(:,2));
    k_yz                = convhull(Vyz(:,1), Vyz(:,2));

    % Identify top 5 tSNR images
    %--------------------------------------------------------------------------
    [v,i]   = sort(max(Y),'descend');
    max_i   = i;
    volM    = [];
    Cmm     = [];

    for m = 1:length(max_i)

        C                   = Y(:,max_i(m));
        Q                   = quantile(C,.8);
        C(C<Q)              = nan;
        Cmm(m,:)            = [min(C(:)) max(C(:))];
        vol                 = surf2vol(V_shifted,F,C,I);
        volM(:,:,:,m)       = vol;

    end


    nRows = size(volM, 4);  % one row per volume/timepoint
    nCols = 3;              % one for each projection: sagittal, coronal, axial
    figure('Units','normalized','Position',[.1 .1 .3 .8])

    for m = 1:nRows

        % Sagittal (X-Z)
        %----------------------------------------------------------------------
        s = subplot(nRows, nCols, (m-1)*nCols + 1); hold on
        plot(Vyz(k_yz,1), Vyz(k_yz,2),'k','LineWidth',4);
        mip1 = rot90(squeeze(max(volM(:,:,:,m), [], 1, 'omitnan')), 3);
        h    = imagesc(mip1);
        axis tight square  off;
        colormap(s,'hot');
        set(h, 'AlphaData', ~isnan(mip1));
        clim([min(Cmm(m,1)) max(Cmm(m,2))])
        if m == 1
            title('Sagittal (X-Z)');
        end
        xlabel(['Model: ' num2str(m)])

        % Coronal (Y-Z)
        %----------------------------------------------------------------------
        s = subplot(nRows, nCols, (m-1)*nCols + 2); hold on
        plot(Vxz(k_xz,1), Vxz(k_xz,2),'k','LineWidth',4);
        mip2 = rot90(squeeze(max(volM(:,:,:,m), [], 2, 'omitnan')), 3);
        h    = imagesc(mip2);
        axis tight square off;
        colormap(s,'hot');
        set(h, 'AlphaData', ~isnan(mip2));
        clim([min(Cmm(m,1)) max(Cmm(m,2))])
        if m == 1
            title('Coronal (Y-Z)');
        end
        xlabel(['Model: ' num2str(m)])

        % Axial (X-Y)
        %----------------------------------------------------------------------
        s = subplot(nRows, nCols, (m-1)*nCols + 3); hold on
        plot(Vxy(k_xy,1), Vxy(k_xy,2),'k','LineWidth',4);
        mip3 = rot90(squeeze(max(volM(:,:,:,m), [], 3, 'omitnan')), 3);
        h    = imagesc(mip3);
        axis tight square off;
        colormap(s,'hot');
        set(h, 'AlphaData', ~isnan(mip3));
        clim([min(Cmm(m,1)) max(Cmm(m,2))])
        if m == 1
            title('Axial (X-Y)');
        end
        xlabel(['Model: ' num2str(m)])

    end
    drawnow
end




% ROI-based model comparisson
%==========================================================================
if strcmpi(S.graphic,'roi_comp') || strcmpi(S.graphic,'all')
    V    = surf_data.vertices;
    F    = surf_data.faces;
    X    = Y';

    varX        = var(X, 1, 'omitnan');           % variance over samples
    mask        = varX > 0 & all(~isnan(X),1);    % exclude NaNs and flat signals
    xyz         = V(mask,:)';
    X           = X(:,mask);
    nv          = size(X,2);
    ns          = size(X,1);
    nu          = 5;
    % nu          = min(ceil(ns/2),nv);


    % get kernel (compact vectors)
    %------------------------------------------------------------------
    nc    = max(fix(nv/nu),1);           % voxels in compact support
    C     = sum(X.^2,1,'omitnan');       % variance of Y
    U     = spalloc(nv,nu,nc*nu);
    L     = sparse(nv,1);
    J     = 1:nv;

    for i = 1:nu

        % find maximum variance voxel
        %--------------------------------------------------------------
        [v,j] = max(C);
        d     = 0;
        for k = 1:size(xyz,1)
            d  = d + (xyz(k,:) - xyz(k,j)).^2;
        end
        [d,j] = sort(d);
        try
            j = j(1:nc);
        end

        % save principal eigenvector
        %--------------------------------------------------------------
        k        = J(j);
        u        = spm_svd(X(:,k)');
        U(k,i)   = u(:,1);
        L(k)     = i;

        % remove compact support voxels and start again
        %--------------------------------------------------------------
        J(j)     = [];
        C(j)     = [];
        xyz(:,j) = [];

    end

    Lfull          = nan(size(mask,2), 1);     % full-size label vector
    Lfull(mask)    = full(L);        % insert masked ROI labels back in place

    R = [];
    for l = 1:max(L)
        R(:,l) = mean(X(:,L==l),2);
    end


    % --- Define camera positions at equal distances ---
    cent = mean(V, 1);
    dist = 1200;
    cam1 = cent + dist * normalize([-1, 1, 1]);        % Oblique Front-Left
    cam2 = cent + dist*1.2 *  normalize([1, -1, 1]);   % Oblique Back-Right
    figure('Units','normalized','Position',[.1 .1 .3 .8])
    t    = tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    colormap(parula)

    % --- View 1: Oblique Front-Left ---
    nexttile
    patch('Faces', F, ...
        'Vertices', V, ...
        'FaceVertexCData', Lfull, ...
        'FaceColor', 'interp', ...
        'EdgeColor', 'none');
    axis equal off vis3d
    campos(cam1);
    camtarget(cent);
    camup([0 0 1]);
    camva(6);                  % Consistent camera view angle
    camproj('perspective');
    camlight
    % lighting gouraud
    % title('Oblique Front-Left')

    % --- View 2: Oblique Back-Right ---
    nexttile
    patch('Faces', F, ...
        'Vertices', V, ...
        'FaceVertexCData', Lfull, ...
        'FaceColor', 'interp', ...
        'EdgeColor', 'none');
    axis equal off vis3d
    campos(cam2);
    camtarget(cent);
    camup([0 0 1]);
    camva(6);
    camproj('perspective');
    camlight
    % lighting gouraud

    % title('Oblique Back-Right')
    % cb = colorbar(t, 'Location', 'eastoutside');
    % cb.Label.String = 'ROI Label Index';
    % title('Spatial Partitions via Local Eigenmodes (ROI labels)');


    nexttile([1 2])
    bar(R')
    xlabel('ROI')
    ylabel('tSNR (%)')
end



function vol = surf2vol(V,F,C,S)

vol   = zeros(S.volDims);

% Rasterise (using triangular subdivision)
%--------------------------------------------------------------------------
S.subdivisionLevel = 4;
N = S.subdivisionLevel;

for f = 1:size(F, 1)

    verts = V(F(f,:), :);
    col   = mean(C(F(f,:)), 'omitnan');

    if isnan(col)
        continue
    end
    % Triangle vertices
    A = verts(1, :);
    B = verts(2, :);
    C_ = verts(3, :);

    % Subdivide triangle into N^2 sub-triangles
    for i = 0:N
        for j = 0:(N - i)

            % Compute barycentric coordinates for triangle centroid
            a1 = i / N;
            b1 = j / N;
            c1 = 1 - a1 - b1;

            a2 = (i + 1) / N;
            b2 = j / N;
            c2 = 1 - a2 - b2;

            a3 = i / N;
            b3 = (j + 1) / N;
            c3 = 1 - a3 - b3;

            % First subtriangle (a1,b1,c1), (a2,b2,c2), (a3,b3,c3)
            centroid1 = (([a1 b1 c1] + [a2 b2 c2] + [a3 b3 c3]) / 3) * verts;
            update_voxel_grid(vol,centroid1, col,S);

            % If not on boundary, second subtriangle
            if i + j < N - 1
                a4 = (i + 1) / N;
                b4 = (j + 1) / N;
                c4 = 1 - a4 - b4;

                centroid2 = (([a2 b2 c2] + [a4 b4 c4] + [a3 b3 c3]) / 3) * verts;
                vol       = update_voxel_grid(vol,centroid2, col,S);
            end
        end
    end
end
vol(vol == 0)   = nan;
% vol = imgaussfilt3(vol, S.sigma); 
 
% 
% for f = 1:size(F, 1)
% 
%     verts = V(F(f,:), :);
%     col   = mean(C(F(f,:)), 'omitnan');
% 
%     % Generate barycentric coordinates to sample inside triangle
%     %----------------------------------------------------------------------
% 
%     for s = 1:S.samplesPerTriangle
% 
%         r1 = rand();
%         r2 = rand();
% 
%         if r1 + r2 > 1
%             r1 = 1 - r1;
%             r2 = 1 - r2;
%         end
% 
%         bary = [1 - r1 - r2, r1, r2];
%         pt   = bary * verts;               % point inside triangle
%         j    = floor(pt ./ S.volSize) + 1; % Map point to voxel coordinates
% 
%         % Ensure index is within bounds
%         %--------------------------------------------------------------
%         if all(j > 0) && all(j <= S.volDims)
% 
%             % Apply Gaussian smoothing kernel around voxel
%             %----------------------------------------------------------
%             for dx = -1:1
%                 for dy = -1:1
%                     for dz = -1:1
% 
%                         jj = j + [dx dy dz];
% 
%                         if all(jj > 0) && all(jj <= S.volDims)
% 
%                             d2       = dx^2 + dy^2 + dz^2;
%                             w        = exp(-d2 / (2 * S.sigma^2));
%                             existing = vol(jj(1), jj(2), jj(3));
%                             newVal   = col * w;
% 
%                             if isnan(existing)
%                                 vol(jj(1), jj(2), jj(3)) = newVal;
%                             else
%                                 vol(jj(1), jj(2), jj(3)) = max(existing, newVal);
%                             end
% 
%                         end
% 
%                     end
%                 end
%             end
% 
%         end
%     end
% end
% vol(vol == 0)   = nan;
function vol = update_voxel_grid(vol,pt, col,S)
j = floor(pt ./ S.volSize) + 1;
if all(j > 0) && all(j <= S.volDims)
    % Store without Gaussian smoothing for now
    vol(j(1), j(2), j(3)) = max(vol(j(1), j(2), j(3)), col);
end
