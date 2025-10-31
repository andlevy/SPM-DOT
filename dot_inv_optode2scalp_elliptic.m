function [W, Vmask] = dot_probe_weights_gaussian(scalp, optodes, varargin)
% DOT_PROBE_WEIGHTS_GAUSSIAN
% Channel-to-vertex weights using anisotropic Gaussian kernels aligned
% with each source–detector pair.
% Widths are specified as distances (mm) that contain 99% of sensitivity.
%
% Inputs
%   scalp.vertices        Nv x 3
%   optodes.sources.pos   Ns x 3
%   optodes.detectors.pos Nd x 3
%   optodes.probe         Nc x 2  [srcIdx detIdx]
%
% Name–value options (all in mm at 99% width)
%   'SigmaX99'      15    along SD axis
%   'SigmaYmid99'   25    perpendicular at SD midpoint
%   'SigmaYend99'   10    perpendicular near optodes
%   'TaperExp'      2     exponent controlling how quickly Y tapers
%   'Cutoff'        4.0   truncate Gaussians at Cutoff*σ (for sparsity)
%   'Normalise'     true  row-normalise so weights sum to 1 per vertex
%
% Outputs
%   W      sparse Nv x Nc  (vertex-by-channel weights)
%   Vmask  logical Nv x 1  vertices with non-zero support

    % Parse options
    ip = inputParser;
    ip.addParameter('SigmaX99',     25,  @(x)isnumeric(x)&&isscalar(x)&&x>0);
    ip.addParameter('SigmaYmid99',  20,  @(x)isnumeric(x)&&isscalar(x)&&x>0);
    ip.addParameter('SigmaYend99',  10,  @(x)isnumeric(x)&&isscalar(x)&&x>0);
    ip.addParameter('TaperExp',      2,  @(x)isnumeric(x)&&isscalar(x)&&x>=1);
    ip.addParameter('Cutoff',      3.0,  @(x)isnumeric(x)&&isscalar(x)&&x>0);
    ip.addParameter('Normalise',   false, @(x)islogical(x)||ismember(x,[0 1]));
    ip.parse(varargin{:});
    p = ip.Results;

    % Conversion factor: 99% width -> sigma
    c99 = 2.576;
    sx  = p.SigmaX99    / c99;
    sy0 = p.SigmaYmid99 / c99;
    sy1 = p.SigmaYend99 / c99;

    V  = double(scalp.vertices);  Nv = size(V,1);
    S  = double(optodes.sources.pos);
    D  = double(optodes.detectors.pos);
    P  = optodes.probe;           Nc = size(P,1);

    I = []; J = []; VAL = [];

    for c = 1:Nc
        s = S(P(c,2),:);
        d = D(P(c,3),:);
        mid = 0.5*(s+d);
        vec = d - s;
        sep = norm(vec);
        if ~(isfinite(sep) && sep > 1), continue, end

        % SD-aligned frame
        ex = vec / sep;
        up = [0 0 1]; if abs(dot(up,ex)) > 0.9, up = [0 1 0]; end
        ey = cross(ex, up); ey = ey / norm(ey);
        ez = cross(ex, ey);

        % vertex coords in SD frame
        R = V - mid;
        X = R*ex.';  Y = R*ey.';  Z = R*ez.';

        % anisotropic widths with taper
        sigx = sx;
        u    = min(1, abs(X)/(sep/2));
        sigy = sy0 - (sy0 - sy1) .* (u.^p.TaperExp);
        sigz = sigy;

        % Gaussian exponent
        E = (X./sigx).^2 + (Y./sigy).^2 + (Z./sigz).^2;

        % truncate for sparsity
        keep = E <= p.Cutoff^2;
        phi  = zeros(Nv,1);
        phi(keep) = exp(-0.5 * E(keep));

        sel = find(phi>0);
        I   = [I; sel];
        J   = [J; repmat(c,numel(sel),1)];
        VAL = [VAL; phi(sel)];
    end

    W = sparse(I,J,VAL,Nv,Nc);

    if p.Normalise
        rs = sum(W,2);
        nz = rs > 0;
        W(nz,:) = spdiags(1./rs(nz),0,nnz(nz),nnz(nz)) * W(nz,:);
        Vmask = nz;
    else
        Vmask = any(W,2);
    end
end
