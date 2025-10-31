function v_mean = dot_mesh_frechetmean(M, vids)
% vids are vertex indices for this label across subjects
% Name,Value: 'Candidates' = [] or vector of vertex ids to restrict the argmin

% p = inputParser;
% p.addParameter('Candidates', [], @(x) isempty(x) || isnumeric(x));
% p.parse(varargin{:});
% cand = p.Results.Candidates;

Nv = size(M.vertices,1);
% if isempty(cand)
% sensible restriction: union of vids plus their 1-ring
A = spm_mesh_adjacency(M) > 0;
ring = vids(:);
ring = unique([ring; find(any(A(:,vids),2))]);
cand = unique(ring);
% end

acc = zeros(numel(cand),1);
for m = 1:numel(vids)
    D = spm_mesh_geodesic(M, vids(m));  % [Nv x 1]
    acc = acc + D(cand).^2;
end

[~,ix] = min(acc);
v_mean = cand(ix);


end