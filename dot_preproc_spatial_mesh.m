function d = dot_preproc_spatial_mesh(s)



D     = dot_load(s);


fsurf = 'scalp_2562.surf.gii';
Mh    = gifti(fullfile(spm('Dir'), 'canonical', fsurf));
R     = D.modalityinfo.nirs(1).R; 


% Channel lines from R.ch_sd: [chan, s_idx, d_idx]
ch   = R.ch_sd;
sidx = ch(:,2);
didx = ch(:,3);

% Gather coordinates
s = R.s.xyzS(:, sidx);   % 3 x Nch
d = R.d.xyzS(:, didx);   % 3 x Nch

% Build NaN-separated segments for a single plot3 call
X = [s(1,:); d(1,:); nan(1,size(ch,1))];
Y = [s(2,:); d(2,:); nan(1,size(ch,1))];
Z = [s(3,:); d(3,:); nan(1,size(ch,1))];


% Optional: label channels at the midpoint
% Midpoints
M = 0.5*(s + d);

% Outward offset: radial from origin
dir    = M ./ vecnorm(M);   % 3 x Nch, normalised outward vectors
offset = 5;              % adjust (in mm) to control how far out labels sit
M      = M + offset * dir;


r                           = 30; % unit: mm
xyz_ch                      = R.ch.xyzH';
nch                         = size(xyz_ch, 1);
xyz_vch                     = zeros(nch, 3);
[vert_interp, xyz_interp]   = spm_fnirs_roivert(xyz_ch, r);

for i = 1:nch
    xyz_vch(i,:) = spm_fnirs_vert_mindist(xyz_ch(i,:), Mh.vertices); 
end

nvert                   = size(Mh.vertices, 1);
W                       = sphericalSplineInterpolate(xyz_vch', xyz_interp', 1e-5, 4);
WY                 = nan(nvert, 1);


DY                  = rand(1,42)';
DY([39,41,38,36])   = 3;
DY([5 7 6])         = 1;
WY(vert_interp, 1) = W * DY;



% Existing figure content
figure; 
subplot(2,2,1)
hold on
patch(export(Mh,'patch'),'facealpha',.5)
plot3(R.s.xyzS(1,:),R.s.xyzS(2,:),R.s.xyzS(3,:),'r.','MarkerSize',40) % sources (MNI)
plot3(R.d.xyzS(1,:),R.d.xyzS(2,:),R.d.xyzS(3,:),'b.','MarkerSize',40) % detectors (MNI)
axis equal

% Plot channel lines
plot3(X(:), Y(:), Z(:), 'c-', 'LineWidth', 5);

text(M(1,:), M(2,:), M(3,:), string(ch(:,1)), ...
     'FontSize', 14, 'Color', [0 0 0], ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
     'BackgroundColor', 'w', 'Margin', 0.1, 'Clipping', 'on');

view([90 0])
axis off

subplot(2,2,2)
hold on
patch(export(Mh,'patch'),'facealpha',.5)
plot3(R.s.xyzS(1,:),R.s.xyzS(2,:),R.s.xyzS(3,:),'r.','MarkerSize',40) % sources (MNI)
plot3(R.d.xyzS(1,:),R.d.xyzS(2,:),R.d.xyzS(3,:),'b.','MarkerSize',40) % detectors (MNI)
axis equal

% Plot channel lines
plot3(X(:), Y(:), Z(:), 'c-', 'LineWidth', 5);

text(M(1,:), M(2,:), M(3,:), string(ch(:,1)), ...
     'FontSize', 14, 'Color', [0 0 0], ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
     'BackgroundColor', 'w', 'Margin', 0.1, 'Clipping', 'on');

view([-90 0])
axis equal off

subplot(2,2,3)
patch(export(Mh,'patch'), ...
      'FaceVertexCData', WY, ...
      'FaceColor', 'flat');
axis equal
% colorbar; % Add colorbar
colormap('hot')
view([90 0])
axis off

subplot(2,2,4)
patch(export(Mh,'patch'), ...
      'FaceVertexCData', WY, ...
      'FaceColor', 'flat');
axis equal
% colorbar; % Add colorbar
colormap('hot')
view([-90 0])
axis  off
