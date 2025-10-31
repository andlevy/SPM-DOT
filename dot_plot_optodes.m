function h = dot_plot_optodes(mesh, optode, mode, varargin)
% Plot optodes and probe links on a surface.
%
% Modes:
%   'sources'   source buttons at optodes.sources.pos
%   'detectors' detector buttons at optodes.detectors.pos
%   'channels'  channel buttons at optodes.channels.pos
%   'probes'    lines between sources and detectors from optodes.probe
%   'all'       plot all of the above
%
% Required fields in optode when a mode is used:
%   sources.pos      [Ns x 3], sources.labels {Ns x 1} optional
%   detectors.pos    [Nd x 3], detectors.labels {Nd x 1} optional
%   channels.pos     [Nc x 3], channels.labels  {Nc x 1} optional
%   probe            [Np x 2] int, columns are [src_idx, det_idx] (1-based)
%
% Name-Value options (globals unless overridden by per-type options):
%   'Radius'            3            base button radius (mm)
%   'Thickness'         0.6          button thickness
%   'Resolution'        24           >=8
%   'FaceAlpha'         1
%   'EdgeAlpha'         0.8
%   'SnapToSurface'     true
%   'OutwardOffset'     0.2
%   'WarnIfGreaterThan' 2.0
%   'EdgeColour'        [0.10 0.10 0.10]
%
% Per-type colours and radii:
%   'ColourSources'     [0.90 0.20 0.20]
%   'ColourDetectors'   [0.20 0.20 0.90]
%   'ColourChannels'    [0.20 0.70 0.20]
%   'ColourProbes'      [0.10 0.10 0.10]  for lines
%   'RadiusSources'     []   if empty, uses 'Radius'
%   'RadiusDetectors'   []
%   'RadiusChannels'    []
%
% Probe rendering:
%   'ProbeLineWidth'    1.5
%   'ProbeAlpha'        0.9
%
% Returns handles struct:
%   h.sources.btn   [Ns x 1] patch
%   h.detectors.btn [Nd x 1] patch
%   h.channels.btn  [Nc x 1] patch
%   h.probes.line   [Np x 1] line
%
% Notes:
%   Snapping uses nearest vertex. Probe endpoints are snapped consistently.

%---------------- Parse args ----------------%
if nargin < 3 || isempty(mode), mode = 'all'; end
if ischar(mode), mode = {lower(mode)}; else, mode = lower(mode); end
if any(strcmp(mode,'all')), mode = {'sources','detectors','probes','fiducials'}; end

ip = inputParser;
ip.addParameter('Radius',            5,      @(x)isnumeric(x)&&isscalar(x)&&x>0);
ip.addParameter('Thickness',         0.6,    @(x)isnumeric(x)&&isscalar(x)&&x>0);
ip.addParameter('Resolution',        24,     @(x)isnumeric(x)&&isscalar(x)&&x>=8);
ip.addParameter('FaceAlpha',         1,      @(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
ip.addParameter('EdgeAlpha',         0,    @(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
ip.addParameter('EdgeColour',        [0.10 0.10 0.10], @(x)isnumeric(x)&&isequal(size(x),[1 3]));
ip.addParameter('FaceColour',        [], @(x)isnumeric(x)&&isequal(size(x),[1 3]));
ip.addParameter('SnapToSurface',     true,   @(x)islogical(x)&&isscalar(x));
ip.addParameter('OutwardOffset',     0.2,    @(x)isnumeric(x)&&isscalar(x));
ip.addParameter('WarnIfGreaterThan', 2.0,    @(x)isnumeric(x)&&isscalar(x)&&x>=0);

% per-type colours
ip.addParameter('ColourSources',   [0.90 0.20 0.20], @(x)isnumeric(x)&&isequal(size(x),[1 3]));
ip.addParameter('ColourDetectors', [0.20 0.20 0.90], @(x)isnumeric(x)&&isequal(size(x),[1 3]));
ip.addParameter('ColourChannels',  [0.20 0.70 0.20], @(x)isnumeric(x)&&isequal(size(x),[1 3]));
ip.addParameter('ColourProbes',    [0.10 0.10 0.10], @(x)isnumeric(x)&&isequal(size(x),[1 3]));
ip.addParameter('ColourFiducials',    [0.1 0.7 0.70], @(x)isnumeric(x)&&isequal(size(x),[1 3]));

% per-type radii
ip.addParameter('RadiusSources',   [], @(x)isempty(x)||(isnumeric(x)&&isscalar(x)&&x>0));
ip.addParameter('RadiusDetectors', [], @(x)isempty(x)||(isnumeric(x)&&isscalar(x)&&x>0));
ip.addParameter('RadiusChannels',  [], @(x)isempty(x)||(isnumeric(x)&&isscalar(x)&&x>0));
ip.addParameter('RadiusFiducials',  [], @(x)isempty(x)||(isnumeric(x)&&isscalar(x)&&x>0));

% probe line options
ip.addParameter('ProbeLineWidth',  3, @(x)isnumeric(x)&&isscalar(x)&&x>0);
ip.addParameter('ProbeAlpha',      1, @(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);

ip.parse(varargin{:});
S = ip.Results;

%---------------- Validate mesh ----------------%
assert(isfield(mesh,'vertices') && isfield(mesh,'faces'), 'mesh requires vertices and faces');
V = double(mesh.vertices);
F = double(mesh.faces);
assert(size(V,2)==3 && size(F,2)==3, 'vertices must be [Nv x 3], faces [Tf x 3]');
Nv = size(V,1); Tf = size(F,1);

%---------------- Vertex normals (outward) ----------------%
C  = mean(V,1);
fn = cross(V(F(:,2),:) - V(F(:,1),:), V(F(:,3),:) - V(F(:,1),:), 2); % 2*area*unitnormal
N  = zeros(Nv,3);
for t = 1:Tf
    tri = F(t,:);
    N(tri,:) = N(tri,:) + fn(t,:);
end
nl = sqrt(sum(N.^2,2)); nl(nl==0) = 1; N = N ./ nl;
toVert = V - C;
flipMask = sum(N.*toVert,2) < 0;
N(flipMask,:) = -N(flipMask,:);

%---------------- Output struct ----------------%
h = struct();
if any(strcmp(mode,'sources')),   h.sources   = struct('btn', gobjects(0,1));   end
if any(strcmp(mode,'detectors')), h.detectors = struct('btn', gobjects(0,1));   end
if any(strcmp(mode,'channels')),  h.channels  = struct('btn', gobjects(0,1));   end
if any(strcmp(mode,'fiducials')), h.fiducials  = struct('btn', gobjects(0,1));   end
if any(strcmp(mode,'probes')),    h.probes    = struct('line', gobjects(0,1));  end

%---------------- Helpers ----------------%
    function [vs, idx, adjmax, adjidx] = snap_points(P)
        % Snap each point to nearest vertex if requested. Also return the
        % vertex indices for reuse by probes. Track max adjustment.
        M = size(P,1);
        vs     = P;
        idx    = zeros(M,1);
        adjmax = 0; adjidx = 0;
        for i = 1:M
            p = double(P(i,:));
            [~, vidx] = min(sum((V - p).^2, 2)); % O(Nv)
            idx(i) = vidx;
            if S.SnapToSurface
                p_surf = V(vidx,:);
            else
                p_surf = p;
            end
            vs(i,:) = p_surf;
            adj = norm(p_surf - p);
            if adj > adjmax, adjmax = adj; adjidx = i; end
        end
    end

    function btn = plot_buttons(Psurf, Ccol, Rrad)
        % Draw oriented “buttons” at positions Psurf with outward normal from surface
        M = size(Psurf,1);
        btn = gobjects(M,1);
        for i = 1:M
            vidx = nearest_vertex_index(Psurf(i,:));  % exact match or nearest
            n  = N(vidx,:); if ~all(isfinite(n)) || norm(n)<eps, n = [0 0 1]; end
            p_draw = Psurf(i,:) + S.OutwardOffset * n;
            [u, v] = tangent_frame(n);
            [Pv, Fc] = build_button(p_draw, u, v, n, Rrad, S.Thickness, S.Resolution);
            btn(i) = patch('Faces', Fc, 'Vertices', Pv, ...
                'FaceColor', Ccol, 'EdgeColor', S.EdgeColour, ...
                'FaceAlpha', S.FaceAlpha, 'EdgeAlpha', S.EdgeAlpha);
        end
    end

    function vidx = nearest_vertex_index(p)
        % Find the nearest vertex index to point p
        [~, vidx] = min(sum((V - p).^2, 2));
    end

%---------------- Fiducials  ----------------%
if any(strcmp(mode,'fiducials'))
    if ~(isfield(optode,'fiducials') && ~isfield(optode.fiducials,'pos'))
        warning('optode.fiducials.pos missing');
    else
        P  = double(optode.fiducials.pos);
        [Psurf, ~, adjmax, adjidx] = snap_points(P);
        if adjmax > 0
            msg = sprintf('fiducials: max snap adjustment = %.3f mm at index %d', adjmax, adjidx);
            if adjmax > S.WarnIfGreaterThan, warning(msg); else, fprintf('%s\n', msg); end
        end
        Rs = S.Radius; if ~isempty(S.RadiusFiducials), Rs = S.RadiusFiducials; end
        if ~isempty(S.FaceColour); Col = S.FaceColour; else, Col = S.ColourFiducials; end
        h.fiducials.btn = plot_buttons(Psurf, Col, Rs);
    end

end

%---------------- Sources ----------------%
if any(strcmp(mode,'sources'))
    assert(isfield(optode,'sources') && isfield(optode.sources,'pos'), 'optode.sources.pos missing');
    P  = double(optode.sources.pos);
    [Psurf, ~, adjmax, adjidx] = snap_points(P);
    if adjmax > 0
        msg = sprintf('sources: max snap adjustment = %.3f mm at index %d', adjmax, adjidx);
        if adjmax > S.WarnIfGreaterThan, warning(msg); else, fprintf('%s\n', msg); end
    end
    Rs = S.Radius; if ~isempty(S.RadiusSources), Rs = S.RadiusSources; end
     if ~isempty(S.FaceColour); Col = S.FaceColour; else, Col =  S.ColourSources; end
    h.sources.btn = plot_buttons(Psurf,Col, Rs);
end

%---------------- Detectors ----------------%
if any(strcmp(mode,'detectors'))
    assert(isfield(optode,'detectors') && isfield(optode.detectors,'pos'), 'optode.detectors.pos missing');
    P  = double(optode.detectors.pos);
    [Psurf, ~, adjmax, adjidx] = snap_points(P);
    if adjmax > 0
        msg = sprintf('detectors: max snap adjustment = %.3f mm at index %d', adjmax, adjidx);
        if adjmax > S.WarnIfGreaterThan, warning(msg); else, fprintf('%s\n', msg); end
    end
    Rd = S.Radius; if ~isempty(S.RadiusDetectors), Rd = S.RadiusDetectors; end
        if ~isempty(S.FaceColour); Col = S.FaceColour; else, Col =  S.ColourDetectors; end
    h.detectors.btn = plot_buttons(Psurf,Col , Rd);
end

%---------------- Channels ----------------%
if any(strcmp(mode,'channels'))
    assert(isfield(optode,'channels') && isfield(optode.channels,'pos'), 'optode.channels.pos missing');
    P  = double(optode.channels.pos);
    [Psurf, ~, adjmax, adjidx] = snap_points(P);
    if adjmax > 0
        msg = sprintf('channels: max snap adjustment = %.3f mm at index %d', adjmax, adjidx);
        if adjmax > S.WarnIfGreaterThan, warning(msg); else, fprintf('%s\n', msg); end
    end
    Rc = S.Radius; if ~isempty(S.RadiusChannels), Rc = S.RadiusChannels; end
     if ~isempty(S.FaceColour); Col = S.FaceColour; else, Col =   S.ColourChannels; end
    h.channels.btn = plot_buttons(Psurf,Col, Rc);
end

%---------------- Probes (source–detector links) ----------------%
if any(strcmp(mode,'probes'))
    % Get source/detector positions (Ns x 3, Nd x 3)
    assert(isfield(optode,'sources') && isfield(optode.sources,'pos'), 'sources required for probes');
    assert(isfield(optode,'detectors') && isfield(optode.detectors,'pos'), 'detectors required for probes');
    Ps  = double(optode.sources.pos);  if size(Ps,2)~=3,  Ps  = Ps.';  end
    Pd  = double(optode.detectors.pos);if size(Pd,2)~=3,  Pd  = Pd.';  end
    Ns  = size(Ps,1); Nd = size(Pd,1);

    % Parse pairs in a tolerant way
    pairs = [];
    if isfield(optode,'probe')
        Praw = [];
        if isstruct(optode.probe) && isfield(optode.probe,'sd')
            Praw = double(optode.probe.sd);
        elseif isnumeric(optode.probe)
            Praw = double(optode.probe);
        end
        assert(~isempty(Praw), 'optode.probe must be numeric [N x 2/3] or struct with field .sd');

        % Accept [src det] or [ch src det]
        if size(Praw,2)==3
            Praw = Praw(:,2:3);
        elseif size(Praw,2)~=2
            error('optode.probe(.sd) must have 2 or 3 columns: [src det] or [ch src det].');
        end

        % Convert from 0-based if present
        if any(Praw(:)==0)
            warning('dot_plot_optodes:probes:zeroBased', ...
                    '0-based probe indices detected; converting to 1-based.');
            Praw = Praw + 1;
        end

        % Remove NaNs and non-integers robustly
        Praw = round(Praw);
        Praw = Praw(all(isfinite(Praw),2), :);

        % Keep only rows in range
        valid = Praw(:,1)>=1 & Praw(:,1)<=Ns & Praw(:,2)>=1 & Praw(:,2)<=Nd;
        if ~all(valid)
            bad = find(~valid);
            warning('dot_plot_optodes:probes:badRows', ...
                    'Skipping %d probe rows out of range: %s', ...
                    numel(bad), mat2str(bad(:)'));
        end
        pairs = Praw(valid,:);
    else
        error('optode.probe missing (use .probe.sd = [src det] or .probe = [ch src det]).');
    end

    % Snap endpoints (reuse if already snapped is fine to recompute here)
    if S.SnapToSurface
        [Ps_surf, idx_s] = snap_points(Ps);
        [Pd_surf, idx_d] = snap_points(Pd);
    else
        Ps_surf = Ps; Pd_surf = Pd; idx_s = zeros(Ns,1); idx_d = zeros(Nd,1);
    end

    % Draw lines
    Np = size(pairs,1);
    h.probes.line = gobjects(Np,1);
    holdstate = ishold; hold on;
    for i = 1:Np
        si = pairs(i,1); di = pairs(i,2);
        p0 = Ps_surf(si,:); p1 = Pd_surf(di,:);
        if S.SnapToSurface
            ns = N(max(1, idx_s(si)),:); nd = N(max(1, idx_d(di)),:);
        else
            ns = [0 0 1]; nd = [0 0 1];
        end
        p0 = p0 + S.OutwardOffset * ns;
        p1 = p1 + S.OutwardOffset * nd;

        % Note: MATLAB line objects don’t support per-object alpha; use RGB only.
        h.probes.line(i) = plot3([p0(1) p1(1)], [p0(2) p1(2)], [p0(3) p1(3)], ...
            '-', 'LineWidth', S.ProbeLineWidth, 'Color', S.ColourProbes);
    end
    if ~holdstate, hold off; end
end


end

%================ helpers ================%

function [u, v] = tangent_frame(n)
n = n(:).'; n = n / max(norm(n), eps);
a = [1 0 0]; if abs(dot(n,a))>0.9, a = [0 1 0]; end
u = cross(n,a); nu = norm(u); if nu<eps, u = [0 1 0]; else, u = u/nu; end
v = cross(n,u); v = v / max(norm(v), eps);
end

function [Pv, Fc] = build_button(c, u, v, n, R, T, Res)
theta = linspace(0, 2*pi, Res+1).'; theta(end) = [];
rim   = R*(cos(theta).*u + sin(theta).*v);
top   = c + rim + 0.5*T*n;
bot   = c + rim - 0.5*T*n;
Pv    = [bot; top; c + 0.5*T*n; c - 0.5*T*n]; % add centres

k  = (1:Res).'; k2 = mod(k,Res) + 1;
Fs = [k, k2, k2+Res, k+Res];     % side quads
Fs1 = [Fs(:,1) Fs(:,2) Fs(:,3)];
Fs2 = [Fs(:,1) Fs(:,3) Fs(:,4)];
Ft  = [ones(Res,1)*(2*Res+1), k+Res, k2+Res]; % top
Fb  = [ones(Res,1)*(2*Res+2), k2, k];         % bottom
Fc  = [Fs1; Fs2; Ft; Fb];
end
