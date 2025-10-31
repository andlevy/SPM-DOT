function p = dot_plot_mesh(g, mode, varargin)
% DOT_PLOT_MESH  Plot mesh or vertexwise heat map with view-aware lighting.
% Usage:
%   p = dot_plot_mesh(g,'scalp', Name,Value, ...)
%   p = dot_plot_mesh(g,'brain', Name,Value, ...)
%   p = dot_plot_mesh(g, C,      Name,Value, ...)   % C is nVertices x 1
%
% Extra Name Value options for both modes:
%   'Alpha'      []     face alpha override
%   'EdgeAlpha'  []     edge alpha override
%   'FaceColor'  []     face colour override
%   'Lighting'   []     lighting override
%   'Offset'     0      outward offset in mm
%   'View'       'iso'  preset viewpoint: left|right|front|back|top|bottom|iso
%
% Extra options for numeric C mode:
%   'CLim'       []     colour limits
%   'Colormap'   []     colormap handle or matrix

V = double(g.vertices);
F = double(g.faces);

% Parse options
Alpha     = [];
EdgeAlpha = [];
FaceColor = [];
FaceAlpha = 1;
Lighting  = [];
Offset    = 0;
CLim      = [];
Colormap_ = [];
ViewOpt   = 'iso';

for k = 1:2:numel(varargin)
    switch lower(varargin{k})
        case 'alpha',      Alpha     = varargin{k+1};
        case 'edgealpha',  EdgeAlpha = varargin{k+1};
        case 'facecolor',  FaceColor = varargin{k+1};
        case 'facealpha',  FaceAlpha = varargin{k+1};
        case 'lighting',   Lighting  = varargin{k+1};
        case 'offset',     Offset    = varargin{k+1};
        case 'clim',       CLim      = varargin{k+1};
        case 'colormap',   Colormap_ = varargin{k+1};
        case 'view',       ViewOpt   = lower(string(varargin{k+1}));
        otherwise, error('Unknown option %s', varargin{k});
    end
end

% Optional outward offset using vertex normals
if Offset ~= 0
    V = V + Offset * vertex_normals_outward(V, F);
end

if ischar(mode)
    % Preserve original defaults
    switch mode
        case 'scalp'
            facecol   = brighten([.8 .7 .6], .3);
            edgealpha = .05;
        case 'brain'
            facecol   = brighten([.7 .7 .6], .3);
            edgealpha = .05;
        otherwise
            error('Unknown char mode %s', mode);
    end
    if ~isempty(FaceColor), facecol    = FaceColor; end
    if ~isempty(FaceAlpha), facealpha  = FaceAlpha; end
    if ~isempty(EdgeAlpha), edgealpha  = EdgeAlpha; end
    if isempty(Lighting),   Lighting   = 'gouraud'; end

    p = patch('Faces', F, 'Vertices', V, ...
              'FaceColor',       facecol, ...
              'FaceAlpha',       facealpha, ...
              'EdgeAlpha',       edgealpha, ...
              'FaceLighting',    Lighting, ...
              'AmbientStrength', 0.3);
    material shiny
        % material([0.25 0.65 0.10 20 1.0]);   % [Ka Kd Ks n Sc]
    axis equal off

    if ~isempty(Alpha), p.FaceAlpha = Alpha; end

else
    % Numeric heat map branch
    C = double(mode);
    if numel(C) ~= size(V,1)
        error('FaceVertexCData length %d must equal number of vertices %d.', numel(C), size(V,1));
    end
    if isempty(Lighting), Lighting = 'none'; end

    % Allow user override of FaceColor, otherwise use interpolated
    fc = 'interp';
    if ~isempty(FaceColor), fc = FaceColor; end

    p = patch('Faces', F, 'Vertices', V, ...
              'FaceVertexCData', C, ...
              'FaceAlpha',FaceAlpha,...
              'FaceColor', fc, ...
              'EdgeColor','none', ...
              'FaceLighting', Lighting);

    if ~isempty(Alpha),     p.FaceAlpha = Alpha; end
    if ~isempty(CLim),      caxis(CLim); end
    if ~isempty(Colormap_), colormap(Colormap_); end
    axis equal off
end

% Apply view preset and a view-aware lighting rig
apply_view_and_lights(ViewOpt, isempty(Lighting));
p.DiffuseStrength = .6;
end

% ----------------- helpers -----------------
function N = vertex_normals_outward(V, F)
Tf = size(F,1); Nv = size(V,1);
e1 = V(F(:,2),:) - V(F(:,1),:);
e2 = V(F(:,3),:) - V(F(:,1),:);
fn = cross(e1, e2, 2);                 % area weighted face normals
I  = F(:);
J  = repelem((1:Tf)', 3, 1);
A  = sparse(I, J, 1, Nv, Tf);
N  = A * fn;                           % accumulate to vertices
N  = N ./ max(eps, sqrt(sum(N.^2,2))); % normalise
Cg = mean(V,1);
flip = sum(N .* (V - Cg), 2) < 0;      % orient outward
N(flip,:) = -N(flip,:);
end

function apply_view_and_lights(viewstr, setLights)
% Map view presets to azimuth and elevation
switch char(viewstr)
    case 'left',    az = -120; el = 10;
    case 'right',   az = 120;  el = 10;
    case 'front',   az = 0;   el = 0;
    case 'back',    az = 180; el = 0;
    case 'top',     az = 0;   el = 90;
    case 'bottom',  az = 0;   el = -90;
    case 'iso',     az = 135; el = 20;
    otherwise,      az = 135; el = 20;
end
view(az, el)

% Rebuild lighting rig only if user did not explicitly set Lighting
if ~setLights
    return
end

% Clear existing lights to avoid stacking intensity across calls
delete(findall(gca,'Type','light'))

% Key light aligned with camera
hKey = camlight('headlight');
set(hKey,'Color',[1 1 1],'Style','local');

% Fill light from the opposite lateral side
hFill = camlight(az + sign(cosd(az))*40, el + 10);
set(hFill,'Color',[0.5 0.5 0.5],'Style','local');

% Rim light from behind to improve depth cues
hRim  = camlight(az + 180, el + 10);
set(hRim,'Color',[0.25 0.25 0.25],'Style','local');

% Conservative material that works for both shaded meshes and heat maps
% material([0.6 0.4 0.0 10 1.0])  % [Ka Kd Ks n Sc] equivalent to slightly dull
% material([0.25 0.65 0.10 20 1.0]);   % lower Ka, stronger Kd, subtle Ks
% material shiny
end
