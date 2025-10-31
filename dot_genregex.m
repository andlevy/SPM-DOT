function regex = dot_genregex(strings)
    % Ensure the input is a cell array of character vectors or strings
    if isstring(strings)
        strings = cellstr(strings);
    end

    % Find the common prefix
    commonPrefix = strings{1};
    for i = 2:numel(strings)
        commonPrefix = extractCommonPrefix(commonPrefix, strings{i});
        if isempty(commonPrefix)
            break; % Stop if there's no common prefix
        end
    end

    % Find the common suffix
    reversedStrings = cellfun(@fliplr, strings, 'UniformOutput', false);
    commonSuffix = reversedStrings{1};
    for i = 2:numel(reversedStrings)
        commonSuffix = extractCommonPrefix(commonSuffix, reversedStrings{i});
        if isempty(commonSuffix)
            break; % Stop if there's no common suffix
        end
    end
    commonSuffix = fliplr(commonSuffix); % Reverse back to normal order

    % Create the regex
    regex = ['^' commonPrefix '.*' commonSuffix '$'];
end

function common = extractCommonPrefix(str1, str2)
    % Find the common prefix of two strings
    minLen = min(length(str1), length(str2));
    common = '';
    for i = 1:minLen
        if str1(i) == str2(i)
            common = [common str1(i)];
        else
            break;
        end
    end
end
