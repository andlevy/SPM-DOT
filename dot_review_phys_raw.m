function [D,figs] = dot_review_phys_raw(S)

% Load data -----------------------------
D           = dot_load(S);
Y           = D.Y;
[Y,mod]     = dot_struct_unflat(Y,'modality');
imod        = find(strcmp(mod,'phys'));

% Get variables
t         = Y(imod).time;
fs        = Y(imod).fs;
y         = Y(imod).y;
units     = Y(imod).units;
%------------------------NG new code below--------------------------------%
k = 1;
Chnum = 1;
figs = {};

[nRows, nCols] = size(y);
if nCols ~= 6
    error('Number of columns in the physiology data is %d.', nCols);
end

variable_names = {'Heart Rate (bpm)', 'HRV (s)', 'Respiration Rate (breaths/min)', ...
    'Respiratory Volume per Time (a.u.)', 'EDA Phasic (μS)', 'EDA Tonic (μS)'};

% -------------------Specifying plot colours ----------------------------%
customColours = [
    0.8500, 0.3250, 0.0980; % Red-orange
    0.4660, 0.6740, 0.1880; % Green
    0.4940, 0.1840, 0.5560; % Purple
    0.3010, 0.7450, 0.9330; % Light Blue
    0.9290, 0.6940, 0.1250; % Yellow
    0.6350, 0.0780, 0.1840; % Dark Red
];


% -------------------------Plot physiology -------------------------------%
figs = figure;
set(figs, 'WindowState', 'maximized');
for i = 1:nCols
    subplot(nCols, 1, i); 
    plot(t, y(:, i), 'Color', customColours(i, :));
    xlabel('Time (s)');
    ylabel(units{i}); 
    title(variable_names{i});
    grid on;
    xlim([min(t) max(t)]);
end

    sgtitle('Raw Physiology Quality Check'); 
end
    
    