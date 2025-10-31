function grand = dot_optode_grandmean(optodes, mesh)
% DOT_OPTODE_GRANDMEAN  Average sources, detectors, fiducials, and channels
% If mesh is provided, use Fréchet mean (geodesics). Otherwise use
% Euclidean mean.

if nargin  < 2
    mesh = [];
end

optodes = spm_cat_struct(optodes{:});

% compute averages
%--------------------------------------------------------------------------
[grand.sources.labels,   grand.sources.pos]   = avg_category('sources',optodes,mesh);
[grand.detectors.labels, grand.detectors.pos] = avg_category('detectors',optodes,mesh);
[grand.fiducials.labels, grand.fiducials.pos] = avg_category('fiducials',optodes,mesh);

% --- channels: derive as midpoints between averaged S and D ---
grand.channels.labels   = unique(vertcat(vertcat(optodes(:).channels).labels));
grand.channels.pos      = nan(numel(grand.channels.labels),3);

for k = 1:numel(grand.channels.labels)

    % look up source+detector label for this channel in first subject
    O    = optodes(1);
    idx = match_labels(O.channels.labels,grand.channels.labels(k));


    sd   = O.probe(idx,2:3);  % assumes probe is [src det]
    sIdx = match_labels(grand.sources.labels, O.sources.labels(sd(1)));
    dIdx = match_labels(grand.detectors.labels, O.detectors.labels(sd(2)));
    if isempty(sIdx) || isempty(dIdx), continue; end

    if ~isempty(mesh)

        vS                      = knnsearch(mesh.vertices, grand.sources.pos(sIdx,:));
        vD                      = knnsearch(mesh.vertices, grand.detectors.pos(dIdx,:));
        grand.channels.pos(k,:) = geodesic_midpoint(mesh, vS, vD);

    else

        grand.channels.pos(k,:) = 0.5*(grand.sources.pos(sIdx,:) + grand.detectors.pos(dIdx,:));

    end

end

function idx = match_labels(list,target)

if iscell(target)
    idx  = find(strcmp(list, target));
else
    idx  = find(list == target);
end


% --- geodesic midpoint helper ---
function p_mid = geodesic_midpoint(M, vS, vD)
[~,~,P] = spm_mesh_geodesic(M, vS, Inf, vD);
poly = P{vD};
if isempty(poly), p_mid = 0.5*(M.vertices(vS,:) + M.vertices(vD,:));
else
    seg = vecnorm(diff(poly,1,1),2,2); L = sum(seg); halfL = 0.5*L;
    acc=0;
    for k=1:numel(seg)
        if acc+seg(k) >= halfL
            t=(halfL-acc)/seg(k);
            p_mid=(1-t)*poly(k,:) + t*poly(k+1,:);
            return
        end
        acc=acc+seg(k);
    end
    p_mid=poly(end,:);
end


% --- helper: average positions for each label ---
function [labs, pos] = avg_category(field,optodes,mesh)

labs    = unique(vertcat(vertcat(optodes(:).(field)).labels));
pos     = nan(numel(labs),3);
 
for k = 1:numel(labs)

    stack = [];
    for i = 1:numel(optodes)
        O   = optodes(i).(field);
        idx = match_labels(O.labels,labs(k));
        if ~isempty(idx)
            stack(end+1,:) = O.pos(idx,:); %#ok<AGROW>
        end
    end

    if isempty(stack), continue; end
    if ~isempty(mesh)
        vids     = knnsearch(mesh.vertices, stack);       % map to vertices
        vmean    = dot_mesh_frechetmean(mesh, vids);      % Fréchet mean vertex
        pos(k,:) = mesh.vertices(vmean,:);
    else
        pos(k,:) = mean(stack,1);
    end
end
