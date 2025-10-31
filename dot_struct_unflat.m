function [s, uelem] = dot_struct_unflat(s, foldnames)
% Inverse of dot_struct_flat, splitting structure based on unique elements
% FORMAT s = dot_struct_unflat(s, fieldnames)

if ~iscell(foldnames)
    foldnames = {foldnames};
end

% Recursive unflattening
if numel(foldnames) > 1

    [s1, ue] = dot_struct_unflat(s, foldnames{1});
    s2       = {}; ue2 = {}; ue1 = {};

    for i = 1:numel(s1)

        [s2{i},ue2{i}] = dot_struct_unflat(s1(i), foldnames(2:end));
        ue1{i}         = repmat(ue(i),1,numel(ue2{i}));

    end

    s2      = dot_struct_cat(s2{:});


    ue1     = horzcat(ue1{:});
    ue2     = horzcat(ue2{:});

    for i = 1:numel(ue1)
        
        uelem{i} = sprintf('%sx%s',char(ue1{i}),char(ue2{i}));

    end
    s     = s2;
    return;
end

fieldname = foldnames{1};

if ~isfield(s, fieldname)
    error(['Field "', fieldname, '" not found in the structure.']);
end

% Identify unique elements in the specified field
uelem  = unique(s.(fieldname), 'stable');
nSplit = numel(uelem);
if ~iscell(uelem)
   uelem =  num2cell(uelem);
end
% Create mask indexing where each unique element occurs
mask = cell(nSplit, 1);
for j = 1:nSplit

    mask{j} = find(ismember(s.(fieldname), uelem{j}));

    if isnumeric(uelem{j})
        uelem{j} = num2str(uelem{j});

    end

end

% Create new structure with nRows elements
unflattened = repmat(struct(), nSplit, 1);
fields      = fieldnames(s);

for i = 1:numel(fields)
    field = fields{i};
    if ismember(field, {'fs', 'rt'})
        % Duplicate single elements for time, fs, rt
        if size(s.(field), 1) ~= 1
            error(['Field "', field, '" must have only one row to duplicate.']);
        end
        for j = 1:nSplit
            unflattened(j).(field) = s.(field);
        end
    elseif strcmp(field, 'time')
        % Assign time vector
        for j = 1:nSplit
            unflattened(j).(field) = s.(field);
        end
    else
        % Assign other fields based on mask
        for j = 1:nSplit
            unflattened(j).(field) = s.(field)(:, mask{j});
        end
    end
end

s   = unflattened;

end
