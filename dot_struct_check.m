function dot_struct_check(in, ref)

    % Ensure input structure does not contain extra fields

    if ischar(ref)
        ref = dot_struct_init(ref);
    end

    inFields  = fieldnames(in);
    refFields = fieldnames(ref);

    % Find extra fields in the input structure
    extraFields = setdiff(inFields, refFields);

    if ~isempty(extraFields)
        error(['The input structure contains invalid fields: ', strjoin(extraFields, ', ')]);
    end


    % Additional checks if ref is 'Y'
    if isfield(ref, 'y')
        ySize    = size(in.y);
        timeSize = length(in.time);

        % Check column consistency
        expectedCols = {'modality', 'chnum', 'chlabel', 'chtype','chdist','chbad','units','custom'};
        for i = 1:numel(expectedCols)
            field = expectedCols{i};
            if isfield(in, field)
                if size(in.(field), 2) ~= ySize(2)
                    error(['Field "', field, '" must have the same number of columns as "y".']);
                end
            end
        end

        % Check row consistency for 'time'
        if timeSize ~= ySize(1)
            error('Field "time" must have the same number of rows as "y".');
        end
    end

    % Additional checks of ref is 'nirs
    if isfield(ref, 'nlambda')
        if strcmpi(in.mode,'intensity')
        elseif strcmpi(in.mode,'od')
        elseif strcmpi(in.mode,'conc')
        end
    end



end
