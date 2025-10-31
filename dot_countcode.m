function T = dot_countcode(root)
%COUNT_MCODE Count MATLAB lines in a folder tree, excluding comments/blanks.
%   T = COUNT_MCODE(ROOT) returns a table with per-file and total counts:
%     physical = all lines
%     code     = lines that are not comments and not blank
%     comments = full-line comments, including %{ %} blocks
%     blanks   = empty or whitespace-only lines

if nargin < 1 || isempty(root), root = pwd; end
% files = dir(fullfile(root, '**', '*.m'));
mfiles     = dir(fullfile(root, '*.m'));
mlappfiles = dir(fullfile(root, '*.mlapp'));
files      = spm_cat_struct(mfiles,mlappfiles);
names = fullfile({files.folder}, {files.name});

physical = zeros(numel(names),1);
code     = zeros(numel(names),1);
comments = zeros(numel(names),1);
blanks   = zeros(numel(names),1);

for i = 1:numel(names)
    txt = fileread(names{i});
    lines = regexp(txt, '\r\n|\n|\r', 'split');  % robust split
    physical(i) = numel(lines);

    inBlock = false;
    for k = 1:numel(lines)
        s = strtrim(lines{k});

        if isempty(s)
            blanks(i) = blanks(i) + 1;
            continue
        end

        % Handle block comments %{ %}
        if ~inBlock
            if startsWith(s, '%{')
                inBlock = true;
                comments(i) = comments(i) + 1;
                % if same line closes the block
                if contains(s, '%}')
                    inBlock = false;
                end
                continue
            end
        else
            comments(i) = comments(i) + 1;
            if contains(s, '%}')
                inBlock = false;
            end
            continue
        end

        % Full-line comment starting with %
        if startsWith(s, '%')
            comments(i) = comments(i) + 1;
            continue
        end

        % Otherwise, count as code
        code(i) = code(i) + 1;
    end
end

T = table(names', physical, code, comments, blanks, ...
    'VariableNames', {'file','physical','code','comments','blanks'});

% Totals row
tot = { '<TOTAL>', sum(physical), sum(code), sum(comments), sum(blanks) };
T = [T; tot]; %#ok<AGROW>

% Pretty print a compact summary
fprintf('Files: %d\n', numel(names));
fprintf('Physical lines: %d\n', sum(physical));
fprintf('Code lines:     %d\n', sum(code));
fprintf('Comments:       %d\n', sum(comments));
fprintf('Blanks:         %d\n', sum(blanks));
end
