function D = dot_load(S)

% dot_load - Loads data structure from input or path
%
% FORMAT: D = dot_load(S)
%
% Inputs:
%   S             - Settings structure or data input, with possible fields:
%       .D        - (Optional) Preloaded data or path/cell array to data
%     or
%       .path     - (Optional) Directory path to search for file
%       .expr     - (Optional) Regular expression to match file in path
%
% Output:
%   D             - Loaded data structure or cell array of structures
%
% Function logic:
%   - If S.D exists, attempts to return it as the data.
%   - If S contains .path and .expr, searches for file using spm_select.
%   - If the result is a file path, loads the file and extracts its first structure.
%   - Handles both single files and cell arrays of file inputs.
%
% Notes:
%   - Supports flexible input: structure, filepath, or nested cell arrays.
%   - Ensures that the output is a MATLAB structure or a cell array of structures.


try
    D = S.D;
catch
    D = S;
end

if isfield(D,'expr')
    
    D = cellstr(spm_select('FPList',D.path,D.expr));
    if isempty(D)
        error('D file not found')
    end

    if numel(D) == 1
        D = D{1};
    end
    
end

if isstruct(D)

    return

elseif ischar(D)

    D      = load(D);
    fnames = fieldnames(D);
    D      = D.(fnames{1});

elseif iscell(D)

    E = D;
    D = {};
    for i = 1:numel(E)

        T.D    = E{i};
        D{i,1} = dot_load(T);

    end

end