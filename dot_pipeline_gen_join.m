function G = dot_pipeline_gen_join(S1,S2)

% append and identify unique
G           = [S1; S2];
G           = G(~cellfun('isempty', G));
keys        = cellfun(@(s) extractBeforeWhitespace(s), G, 'UniformOutput', false);
[~, idx]    = unique(keys, 'stable');  % 'stable' keeps the original order
G           = G(idx);

function key = extractBeforeWhitespace(s)
tokens = regexp(strtrim(s), '^\S+', 'match');
if ~isempty(tokens)
    key = tokens{1};
else
    key = '';
end
