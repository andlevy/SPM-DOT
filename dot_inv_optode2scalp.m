function [Vmask, Vmask_perCh, W] = dot_inv_optode2scalp(scalp, optodes, varargin)
% Use probe geometry to build a scalp mask and interpolation weights.
%
% Inputs
%   scalp.vertices [Nv x 3], scalp.faces [Tf x 3]
%   optodes.sources.pos [Ns x 3], optodes.detectors.pos [Nd x 3]
%   optodes.probe        [Nc x 2]  % each row: [srcIdx, detIdx]
%
% Name–Value
%   'Margin'   (mm)  default 10
%   'Kappa'           default 0.8   % σ = κ * sep/2
%
% Outputs
%   Vmask        [Nv x 1] logical   union of all channel “bananas”
%   Vmask_perCh  [Nv x Nc] logical  per-channel masks
%   W            sparse(Nv,Nc)      normalised weights for Nc channels

    p = inputParser;
    p.addParameter('Margin',10);
    p.addParameter('Kappa',0.8);
    p.parse(varargin{:});
    mrg   = p.Results.Margin;
    kappa = p.Results.Kappa;

    V  = double(scalp.vertices);
    F  = double(scalp.faces);
    Nv = size(V,1);

    % --- build edge-weighted graph with edge lengths
    E = [F(:,[1 2]); F(:,[2 3]); F(:,[3 1])];
    E = sort(E,2);
    E = unique(E,'rows');
    L = vecnorm(V(E(:,1),:) - V(E(:,2),:), 2, 2);
    G = graph(E(:,1), E(:,2), L, Nv);

    S = double(optodes.sources.pos);
    D = double(optodes.detectors.pos);
    P = optodes.probe;           % Nc x 2 (srcIdx, detIdx)
    Nc = size(P,1);

    % locate nearest scalp vertices to each source/detector
    idxS = knnsearch(V, S);
    idxD = knnsearch(V, D);

    Vmask        = false(Nv,1);
    Vmask_perCh  = false(Nv,Nc);

    I = []; J = []; VAL = [];    % for sparse W (Nv x Nc)

    for c = 1:Nc
        s = idxS(P(c,2));
        d = idxD(P(c,3));

        % geodesic distances from s and d
        Ds = distances(G, s, 1:Nv);   % 1 x Nv
        Dd = distances(G, d, 1:Nv);

        sep   = distances(G, s, d);
        sigma = max(1, kappa * sep / 2);

        % banana mask: inside ellipse on the mesh
        inBanana = (Ds + Dd) <= (sep + 2*mrg);
        Vmask_perCh(:,c) = inBanana;
        Vmask = Vmask | inBanana(:);

        % product kernel weights, zero outside mask
        w = exp(-(Ds.^2 + Dd.^2) / (2*sigma^2)).';
        w(~inBanana) = 0;

        sel = find(w > 0);
        I   = [I; sel];
        J   = [J; c*ones(numel(sel),1)];
        VAL = [VAL; w(sel)];
    end

    % assemble and normalise weights per vertex
    W = sparse(I, J, VAL, Nv, Nc);
    rowsum = sum(W,2);
    nz = rowsum>0;
    W(nz,:) = spdiags(1./rowsum(nz),0,nnz(nz),nnz(nz)) * W(nz,:);

    % vertices with no support stay all-zero in W; use Vmask to drop them
end
