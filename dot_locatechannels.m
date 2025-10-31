function [x,y,z,mask] = dot_locatechannels(xyz,mesh,plot_mask)

if nargin < 4; plot_mask = true; end

% Ensure channels are Nc x 3
if size(xyz,2) == 3, C = double(xyz); else, C = double(xyz.'); end  % Nc x 3
% xyz can be N×3 or 3×N. Make robust extractors:
if size(xyz,2) == 3
    x = xyz(:,1);
    y = xyz(:,2);
    z = xyz(:,3);
elseif size(xyz,1) == 3
    x = xyz(1,:).';
    y = xyz(2,:).';
    z = xyz(3,:).';
else
    error('xyz must be N×3 or 3×N.');
end


% Get mesh elements
%--------------------------------------------------------------------------
V  = double(mesh.vertices);
F  = double(mesh.faces);
Nv = size(V,1);


%% Create Mask
%--------------------------------------------------------------------------
r_mm = 15;

% -------- 1) Peripheral channels via concave hull in a local 2D embedding
[coeff,score]   = pca(C,'Centered',true);
P               = score(:,1:2);                     % Nc x 2
shrink          = 1;                                % tune if needed
k               = boundary(P(:,1), P(:,2), shrink); % indices forming boundary polygon
perim_ch_idx    = unique(k);                        % boundary channels (indices into C)
perim_verts     = knnsearch(V, C(perim_ch_idx,:));  % vertex indices on mesh

% Build mesh graph with edge lengths as weights
TR              = triangulation(F, V);
E               = TR.edges;                               % [Ne x 2]
i               = E(:,1); 
j               = E(:,2);
w               = sqrt(sum((V(i,:) - V(j,:)).^2, 2));     % Euclidean edge lengths
G               = graph(i, j, w, Nv);

% Multi-source geodesic distance from all peripheral vertices
D               = distances(G, perim_verts, 1: Nv);  % size = numel(perim_verts) x Nv
dmin            = min(D, [], 1)';                 % Nv x 1
mask            = dmin <= r_mm;                        % logical Nv x 1

if plot_mask
    % Extract the r_mm isodistance polyline on the surface for plotting
    cross = (dmin(i) < r_mm & dmin(j) >= r_mm) | (dmin(i) >= r_mm & dmin(j) < r_mm);
    ie = i(cross); je = j(cross);
    ti = (r_mm - dmin(ie)) ./ (dmin(je) - dmin(ie));     % interpolation factor along edge
    ti = max(min(ti,1),0);                                % guard against numerical issues
    B = V(ie,:) + ti.*(V(je,:) - V(ie,:));                % boundary points ~ on the 15 mm contour

    % -------- Visualise
    figure; hold on
    trisurf(F, V(:,1), V(:,2), V(:,3), double(mask), ...
        'EdgeColor','none','FaceColor','interp');
    colormap([0.8 0.8 0.8; 0 0.45 0.74]);                 % grey outside, blue inside
    axis equal off; camlight head; material dull
    plot3(C(:,1),C(:,2),C(:,3),'r.','MarkerSize',16)      % all channels
    plot3(C(perim_ch_idx,1),C(perim_ch_idx,2),C(perim_ch_idx,3), ...
          'ko','MarkerSize',6,'LineWidth',1.5)            % periphery channels
    plot3(B(:,1),B(:,2),B(:,3),'k.','MarkerSize',8)       % 15 mm boundary samples
    title('Mask within 15 mm of peripheral channels')
end


%% Expand channel locations along surface normals
%--------------------------------------------------------------------------
eps_mm          = 3;                            % % Choose a small offset in your coordinate units

TR              = triangulation(F, V);
VN              = vertexNormal(TR);                 % Nv x 3
cent            = mean(V,1);
to_vert         = V - cent;                    % Nv x 3
flip_idx        = sum(VN .* to_vert, 2) < 0;  % inward normals
VN(flip_idx,:)  = -VN(flip_idx,:);
idx             = knnsearch(V, C);                 % Nc x 1
n               = VN(idx, :);                      % Nc x 3, outward unit normals
C_off           = C + eps_mm * n;                % Nc x 3, nudged outward

x               = C_off(:,1);
y               = C_off(:,2);
z               = C_off(:,3);

% %% Interpolate data onto mesh
% %--------------------------------------------------------------------------
% Xq      = double(Mh.vertices(:,1));
% Yq      = double(Mh.vertices(:,2));
% Zq      = double(Mh.vertices(:,3));
% F       = scatteredInterpolant(x, y, z, v, 'nearest', 'nearest');  % method, extrap
% T    = F(Xq, Yq, Zq);
% T(~mask) = 0;
% 
% % Smooth with normalised Laplacian and reapply mask
% GL  = spm_mesh_smooth(Mh);                   % adjacency
% T = spm_mesh_smooth(GL, T, smooth);
% T(~mask) = 0;                             % clip bleeding
% 
% 
% 
% 
% 
% figure
% hold on
% fa = 1;
% ca = [1 1 1];
% axis equal vis3d off; camlight head; material dull;
% trisurf(Mh.faces, Mh.vertices(:,1), Mh.vertices(:,2), Mh.vertices(:,3), ...
%         'FaceAlpha', fa, 'EdgeColor','none','FaceColor',ca);
% trisurf(Mh.faces, Xq, Yq, Zq, T, ...
%     'EdgeColor','none', 'FaceColor','interp');
% axis equal off; camlight head; material dull; colorbar
% plot3(xyz(1,:),xyz(2,:),xyz(3,:),'r.','MarkerSize',20)
% % plot3(x,y,z,'b.','MarkerSize',20)
% clim([8 12])