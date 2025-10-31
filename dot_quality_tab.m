classdef dot_quality_tab
    properties (Access = private)
        T table
        ModalTypes struct
    end
    
    methods
        % Constructor: Initialize table with predefined modal types and default values
        function obj = dot_quality_tab(S, Ch)
            obj.T           = table();
            obj.ModalTypes  = struct(); % Store modal types dynamically
            
            % First column: Ch (Channel Numbers)
            obj.T.Ch = Ch(:); % Ensure Ch is a column vector

            % Iterate over structure array S and initialize table
            for i = 1:numel(S)

                colName                     = S(i).sname;
                obj.ModalTypes.(colName)    = struct('type', S(i).type, 'default', S(i).default);
                obj.T.(colName)             = obj.getDefaultColumn(S(i).type, S(i).default, numel(Ch));
            
            end

        end

        % Function to modify full column or single element
        function obj = setTable(obj, columnName, values, rowIndex)

            if isfield(obj.ModalTypes, columnName)

                modalInfo = obj.ModalTypes.(columnName);
                modalType = modalInfo.type;
                
                % Modify entire column if no rowIndex is provided
                if nargin < 4

                    if obj.validateEntry(modalType, values)
                        obj.T.(columnName) = values;
                    else
                        error('Invalid values for column "%s" with modal type "%s".', columnName, modalType);
                    end

                else

                    % Modify single element
                    if obj.validateEntry(modalType, values)
                        obj.T.(columnName)(rowIndex) = values;
                    else
                        error('Invalid value for column "%s" with modal type "%s".', columnName, modalType);
                    end

                end

            else
                error('Column "%s" is not allowed. Only predefined columns can be modified.', columnName);
            end

        end

        % Override subsasgn to block direct modifications to obj.T
        function obj = subsasgn(obj, S, value)
            if strcmp(S(1).type, '.') && strcmp(S(1).subs, 'T')
                if numel(S) > 1 && strcmp(S(2).type, '.')
                    columnName = S(2).subs;
                    % Prevent new column creation
                    if ~isfield(obj.ModalTypes, columnName) && ~strcmp(columnName, 'Ch')
                        error('Cannot add column "%s". Only predefined columns are allowed.', columnName);
                    end
                end
            end
            obj = builtin('subsasgn', obj, S, value);
        end

        % Function to retrieve the internal table
        function T = getTable(obj)
            T = obj.T;
        end

    end
    
    methods (Access = private)

        % Function to validate entries based on modal type
        function isValid = validateEntry(~, modalType, values)
            switch modalType
                case 'logical'
                    isValid = all(islogical(values)); % Only true/false
                case 'likert5'
                    isValid = all(ismember(values, 1:5)); % Must be 1 to 5
                case 'continuous'
                    isValid = isnumeric(values); % Any numeric value allowed
                case 'even'
                    isValid = all(mod(values,2) == 0); % Only even numbers
                otherwise
                    isValid = true; % No constraints
            end
        end

        % Function to return a default column based on modal type and default value
        function defaultColumn = getDefaultColumn(~, modalType, defaultValue, numRows)
           
            switch modalType
                case 'logical'
                    defaultColumn = repmat(defaultValue, numRows, 1); % Default logical array
                case 'likert5'
                    defaultColumn = repmat(defaultValue, numRows, 1); % Default Likert values
                case 'continuous'
                    defaultColumn = repmat(defaultValue, numRows, 1); % Default numeric values
                case 'even'
                    if mod(defaultValue, 2) ~= 0
                        error('Default value for "even" type must be an even number.');
                    end
                    defaultColumn = repmat(defaultValue, numRows, 1); % Default even values
                otherwise
                    defaultColumn = repmat(defaultValue, numRows, 1); % Default generic values
            end

        end
    end
end
