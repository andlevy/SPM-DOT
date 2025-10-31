function out = dot_struct_fill(mode,in)

if nargin == 1
    in = mode;
    % identify struct
    %----------------
    if isfield(in,'y')
        mode = 'Y';
    elseif isfield(in,'nlambda')
        mode = 'nirs';
    elseif isfield (in,'SubID')
        mode = 'D';
    elseif isfield (in,'system')
        mode = 'phys';
    end
end
% Initialize the reference structure using dot_struct_init
ref = dot_struct_init(mode);

% Check for extra fields in input structure
dot_struct_check(in, ref);

% If in is empty, return the initialized structure
if isempty(in)
    out = ref;
    return;
end

% Ensure in has all fields from ref
refFields = fieldnames(ref);

for i = 1:numel(refFields)
    field = refFields{i};
    if ~isfield(in, field)
        % Fill missing field with default value from ref
        in.(field) = ref.(field);
        warning(['missing field: ' field])
    end
end

% Ensure if a field has entry that there are no empty elements
for i = 1:numel(refFields)
    field = refFields{i};
    if strcmp(field,'y')
        continue
    end

    if iscell(in.(field)) && any(cellfun(@isempty,in.(field))) && ~all(cellfun(@isempty,in.(field)))
       
        iempty   = cellfun(@isempty,in.(field));
        itemp    = find(~iempty,1);
        template = in.(field){itemp};

        % Replace empty cells with appropriate placeholders
        for j = 1:numel(in.(field))
            if isempty(in.(field){j})
                if isnumeric(template)
                    in.(field){j} = NaN;
                elseif ischar(template)
                    in.(field){j} = '';
                elseif islogical(template)
                    in.(field){j} = false;
                elseif isstruct(template)
                    in.(field){j} = struct();
                else
                    warning(['Unhandled field type for field: ' field])
                end
            end
        end

    elseif any(isempty(in.(field)))  && ~all(isempty(in.(field)))
        iempty   = isempty(in.(field));
        itemp    = find(~iempty,1);
        template = in.(field)(itemp);
        % defaultValue = ref.(field);
        % Determine the appropriate default placeholder
        for j = 1:length(in.(field))
            if isnumeric( template)
                in.(field)(j) = NaN;
            elseif ischar( template)
                in.(field)(j) = '';
            elseif islogical( template)
                in.(field)(j) = false;
            elseif iscell( template)
                in.(field)(j) = cell(size(defaultValue));
            elseif isstruct( template)
                in.(field)(j) = struct();
            else
                warning(['Unhandled field type for field: ' field])
            end
        end
    end
end

% Rearrange fields in 'in' to match the order in 'ref'
in  = orderfields(in, ref);
out = in;

end
