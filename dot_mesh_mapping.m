function R = dot_mesh_mapping(gp, pial, Tvals)
%DOT_MESH_MAPPING  Nearest-neighbour projection from source mesh to target mesh.
%   R = dot_mesh_mapping(gp, pial, Tvals)
%
%   gp   : source gifti or struct with .vertices (Ns x 3)
%   pial : target gifti or struct with .vertices (Nt x 3)
%   Tvals: Ns x 1 (or 1 x Ns) values defined at gp vertices; NaN ignored
%
%   R    : Nt x 1 values at target vertices

    % Extract vertices
    Vs = get_vertices(gp);
    Vt = get_vertices(pial);

    % Input checks
    if size(Vs,2) ~= 3 || size(Vt,2) ~= 3
        error('Vertices must be N x 3.');
    end
    Tvals = Tvals(:);
    if numel(Tvals) ~= size(Vs,1)
        error('Length of Tvals (%d) must match number of source vertices (%d).', ...
              numel(Tvals), size(Vs,1));
    end

    % Mask invalid source samples
    m = isfinite(Tvals);
    if ~any(m)
        R = nan(size(Vt,1),1);
        return
    end

    % Nearest-neighbour in 3D (volume-to-surface or mesh-to-mesh)
    F = scatteredInterpolant( ...
            double(Vs(m,1)), double(Vs(m,2)), double(Vs(m,3)), ...
            double(Tvals(m)), ...
            'nearest', ...   % interpolation
            'none');      % extrapolation (for targets outside convex hull)

    R = F(double(Vt(:,1)), double(Vt(:,2)), double(Vt(:,3)));
    R = R(:);
end

function V = get_vertices(obj)
    if isa(obj,'gifti')
        V = double(obj.vertices);
    elseif isstruct(obj) && isfield(obj,'vertices')
        V = double(obj.vertices);
    elseif ishghandle(obj) % patch handle
        V = double(get(obj,'Vertices'));
    else
        error('Unsupported mesh type for vertices extraction.');
    end
end
