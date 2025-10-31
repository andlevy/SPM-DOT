function [Y,phys] = dot_initialise_phys_opensignals(S)
% Script to load and process OpenSignals data

% Step 1: Load file and read contents
filename = spm_select('FPList',S.phys.path,S.phys.expr);
rawData  = fileread(filename);

% Step 2: Parse header and extract metadata
headerEndIndex  = strfind(rawData, '# EndOfHeader');
headerContent   = rawData(1:headerEndIndex);

% Step 3: Extract metadata
metadata = struct();
headerLines = regexp(headerContent, '\n', 'split');
for i = 1:length(headerLines)
    line = headerLines{i};
    if contains(line, 'sampling rate')
        metadata.SamplingRate = str2double(extractBetween(line, '"sampling rate": ', ','));
    end
    if contains(line, '"channels"')
        metadata.Channels = str2num(char(extractBetween(line, '"channels": [', ']')));
    end
    if contains(line, '"sensor"')
        Sensor = regexp(extractBetween(line, '"sensor": [', ']'), '["](.*?)["]', 'tokens');
        metadata.Sensor = [Sensor{:}];
    end
    if contains(line, '"label"')
        metadata.Label = regexp(extractBetween(line, '"label": [', ']'), '["](.*?)["]', 'tokens');
        metadata.Label = [metadata.Label{:}];
    end
    if contains(line, '"device"')
        metadata.Device = extractBetween(line, '"device": "', '"');
    end
    if contains(line, '"device name"')
        metadata.DeviceName = extractBetween(line, '"device name": "', '"');
    end
    if contains(line, '"date"')
        metadata.Date = extractBetween(line, '"date": "', '"');
    end
    if contains(line, '"time"')
        metadata.Time = extractBetween(line, '"time": "', '"');
    end
end

xyz_i   = 1;
xyz_lab = {'x','y','z'};

for s = 1:numel(metadata.Sensor)
    switch lower(metadata.Sensor{s}{1})
        case 'ecg'
            type = 'cardio';
        case 'eda'
            type = 'eda';
        case 'bvp'
            type = 'cardio';
        case 'respiration'
            type  = 'resp';
        case 'xyz'
            type = 'motion';
            metadata.Sensor{s}{1} = [metadata.Sensor{s}{1} '(' xyz_lab{xyz_i} ')'];
            xyz_i = xyz_i +1;
        otherwise
            type = 'other';
    end
    metadata.Type{s} = type;
end

% Step 4: Load data into a table
data        = readmatrix(filename, 'FileType', 'text');
y           = data(:, 3:end); % Columns CH1 to CH7
ns          = size(y,1);
time        = (0:(ns-1)) * (1/metadata.SamplingRate);

phys                = [];
phys.original_file  = filename;
phys.device         = metadata.Device;
phys.devicename     = metadata.DeviceName;
phys.acq_date       = metadata.Date;
phys.acq_time       = metadata.Time;
phys                = dot_struct_fill('phys',phys);

% Initialise P (phys data)
%--------------------------------------------------------------------------
Y                   = [];
Y.y                 = y;
Y.modality          = repelem({'phys'},size(y,2));
Y.chnum             = 1:size(y,2);
Y.chlabel           = [metadata.Sensor{:}];
Y.chtype            = metadata.Type;%extractBefore(tmp.labels,' (');
Y.chbad             = false(1,size(y,2));
Y.chdist            = cell(1,size(y,2));
Y.chloc             = nan(3,size(y,2));
Y.custom            = repelem({''},size(y,2));
Y.time              = time(:);
Y.units             = repelem({''},size(y,2));
Y                   = dot_struct_fill('Y',Y);



