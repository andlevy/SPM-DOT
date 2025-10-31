function dot_pipeline_gen_check(S1, S2)
% DOT_PIPELINE_GENCHECK Check that two cell arrays of strings match up to the first whitespace, regardless of order,
% while removing fields that start with 'S.D'

    % Filter out fields starting with 'S.D'
    S1 = filter_out(S1);
    S2 = filter_out(S2);

    % Remove target string if present
    target = 'S=[];';

    if ~isempty(S1) && strcmp(regexprep(S1{1}, '\s+', ''), target)
        S1(1) = [];
    end
  

    if ~isempty(S2) && strcmp(regexprep(S2{1}, '\s+', ''), target)
        S2(1) = [];
    end

    if isempty(S1) && isempty(S2)
        return
    end

    % Validate inputs
    if ~iscell(S1) || ~iscell(S2)
        error('Both inputs must be cell arrays of strings.');
    end

    % Extract identifiers (before first whitespace)
    keysD = extract_keys(S1);
    keysS = extract_keys(S2);

    % Sort for comparison
    keysD = sort(keysD);
    keysS = sort(keysS);

    % Compare
    if isequal(keysD, keysS)
        disp('Genscript matches.');
    else
        disp('Genscript does NOT match with function settings.');

        % Show differences
        missingInS = setdiff(keysD, keysS);
        missingInD = setdiff(keysS, keysD);

        if ~isempty(missingInS)
            warning(['Missing in S2: ' strjoin(missingInS, ', ')]);
        end

        if ~isempty(missingInD)
            warning(['Missing in S1: ' strjoin(missingInD, ', ')]);
        end

        error('Cannot proceed - contact support');
    end
end

function keys = extract_keys(cellArray)
    % Extract the part before the first whitespace
    n = numel(cellArray);
    keys = cell(n, 1);
    for i = 1:n
        str = strtrim(cellArray{i});
        tokens = regexp(str, '^\S+', 'match');
        if ~isempty(tokens)
            keys{i} = tokens{1};
        else
            keys{i} = '';
        end
    end
end

function filtered = filter_out(cellArray)
    % Filter out entries where the first token starts with 'S.D', 'S.SubID', or 'S.save'
    filtered = {};
    exclusion_prefixes = {'S.D', 'S.SubID', 'S.save'};

    for i = 1:numel(cellArray)
        str = strtrim(cellArray{i});
        tokens = regexp(str, '^\S+', 'match');
        if isempty(tokens)
            filtered{end+1} = cellArray{i}; %#ok<AGROW>
        else
            firstToken = tokens{1};
            % Check if the token starts with any exclusion prefix
            exclude = false;
            for j = 1:numel(exclusion_prefixes)
                if startsWith(firstToken, exclusion_prefixes{j})
                    exclude = true;
                    break;
                end
            end
            if ~exclude
                filtered{end+1} = cellArray{i}; %#ok<AGROW>
            end
        end
    end
end