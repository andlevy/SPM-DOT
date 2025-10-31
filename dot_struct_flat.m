function s = dot_struct_flat(varargin)
% Flattens a structure array by concatenating each field along the second dimension
% FORMAT s = dot_struct_flat(s)

if nargin > 1
    s = dot_struct_cat(varargin{:});
else
    s = varargin{1};
end

fields = fieldnames(s);


% Concatenate fields along the second dimension
flattened = struct();
for i = 1:numel(fields)
    field = fields{i};
    if ismember(field, {'fs', 'rt'})
        % Check if all stored values are the same
        uniqueValues = unique(vertcat(s.(field)), 'rows');
        if size(uniqueValues, 1) ~= 1
            error(['Field "', field, '" must have identical values across all entries.']);
        end
        flattened.(field) = uniqueValues(1, :);
    elseif strcmpi(field,'time')
        time = horzcat(s.(field));
        if sum(diff(time,[],2)) ~= 0
            error('Time vectors are not identical')
        end
        flattened.(field) = time(:,1);
    else
        flattened.(field) = horzcat(s.(field));
    end
end
s   = dot_struct_fill(flattened);

% s = flattened;

end
