function D = dot_preproc_motion_hmrwavelet(S)

% dot_preproc_motion_hmrwavelet - Motion artifact correction using wavelet-based approach
%
% FORMAT: D = dot_preproc_motion_hmrwavelet(S)
%
% Inputs:
%   S                 - Settings structure with fields:
%       .iqr          - Threshold multiplier for interquartile range (default: 1.5). Set to <0 to skip correction.
% Outputs:
%   D - Structure with corrected data in D.Y for the fNIRS modality.
%
% Notes:
%   - Uses a wavelet decomposition to identify and suppress motion artifacts.
%   - Based on Molavi et al. (2012), with discrete wavelet transforms.
%   - Loads a wavelet basis file (db2.mat) from known paths.
%   - Set S.iqr < 0 to skip motion correction and output uncorrected data.
%   - Intended for use with the dot toolbox’s data structure (D).
%
% Example:
%   S.iqr = 1.5;
%   D     = dot_preproc_motion_hmrwavelet(S);



settings_only = false;
if ischar(S) && strcmp(S,'S')
    S = [];
    settings_only = true;
elseif ischar(S) && contains(S,'genscript')
    D = genscript(S);
    return
end

try S.iqr;               catch, S.iqr = 1.5;       end


if settings_only
    D = gencode(S)';
    return
end


dot_banner('progress',mfilename)

% Load up data
%--------------------------------------------------------------------------
D       = dot_load(S);

% Check wavelet toolbox is installed
%--------------------------------------------------------------------------
use_prompt = false;

v = ver;
hasWaveletToolbox = any(strcmp({v.Name}, 'Wavelet Toolbox'));
if ~hasWaveletToolbox

    if use_prompt
        % Create warning message
        msg = sprintf(['Wavelet Toolbox is required but not installed.\n\n', ...
            'Without it, motion artifact correction will be skipped.\n\n', ...
            'Do you want to proceed without motion artifact correction?']);

        % Display warning dialog with Yes/No options
        choice = questdlg(msg, ...
            'Missing Wavelet Toolbox', ...
            'Yes, Proceed', 'No, Cancel', 'No, Cancel');

        % Handle user response
        switch choice
            case 'Yes, Proceed'
                warning('Proceeding without Wavelet Toolbox. Motion artifact correction will be skipped.');
                % Set flag to skip motion artifact correction
                % skipMotionCorrection = true;
            case 'No, Cancel'
                error('Installation cancelled. Please install Wavelet Toolbox from Add-Ons and try again.');
            otherwise
                % User closed dialog (treated as cancel)
                error('Installation cancelled. Please install Wavelet Toolbox from Add-Ons and try again.');
        end


    else
        warning('Proceeding without Wavelet Toolbox. Motion artifact correction will be skipped.');
    end

    return
else
    fprintf('Wavelet Toolbox found. Proceeding with installation...\n');

end






for s = 1:numel(D.Y)

    Y       = D.Y(s);
    [Y,mod] = dot_struct_unflat(Y,'modality');
    imod    = find(strcmp(mod,'nirs'));
    dod     = Y(imod).y;
    SD      = D.modalityinfo.nirs(s).SD;
    iqr     = S.iqr;

    if exist('turnon')
        if turnon==0
            dodWavelet = dod;
            return;
        end
    end
    if iqr<0
        dodWavelet = dod;
        return;
    end

    try SD.MeasListAct; catch, SD.MeasListAct = ones(length(SD.MeasList),1); end

    mlAct           = SD.MeasListAct;   % prune bad channels
    lstAct          = find(mlAct==1);
    dodWavelet      = dod;
    SignalLength    = size(dod,1);      % #time points of original signal
    N               = ceil(log2(SignalLength)); % #of levels for the wavelet decomposition
    DataPadded      = zeros (2^N,1);    % data length should be power of 2
    p               = ffpath2('db2.mat');
    fprintf('Loading %s\n', [p, '/db2.mat']);
    load([p, '/db2.mat']);              % Load a wavelet (db2 in this case)
    qmfilter        = qmf(db2,4);       % Quadrature mirror filter used for analysis
    L               = 4;                % Lowest wavelet scale used in the analysis
    dodWaveletLocal = zeros(size(dod)); % Local version for parfor compatibility

    for ii = 1:length(lstAct)

        idx_ch                          = lstAct(ii);
        DataPadded(1:SignalLength)      = dod(:,idx_ch);  % zeros pad data to have length of power of 2
        DataPadded(SignalLength+1:end)  = 0;
        DCVal                           = mean(DataPadded);
        DataPadded                      = DataPadded-DCVal;    % removing mean value
        DataLength                      = size(DataPadded,1);
        [yn NormCoef]                   = NormalizationNoise(DataPadded',qmfilter);
        StatWT                          = WT_inv(yn,L,N,'db2'); % discrete wavelet transform shift invariant
        [ARSignal wcTI]                 = WaveletAnalysis(StatWT,L,'db2',iqr,SignalLength);  % Apply artifact removal
        ARSignal                        = ARSignal/NormCoef+DCVal;
        dodWavelet(:,idx_ch)            = ARSignal(1:SignalLength);

    end

    switch D.modalityinfo.nirs(s).mode
        case {'od','intensity'}
            n       = D.modalityinfo.nirs(s).nlambda;
            labels  = D.modalityinfo.nirs(s).lambdalabels;
        case 'conc'
            n       = D.modalityinfo.nirs(s).nchromo;
            labels  = D.modalityinfo.nirs(s).chromlabels;
    end

    Y(imod).y   = dodWavelet;
    Y           = dot_struct_flat(Y);
    D.Y(s)      = Y;
end

dot_banner('complete',mfilename)
% ---------------------------------------------------------------------

function pth = ffpath2(fname)
%   FFPATH    Find file path
%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% The function browses very fast current directory and directories known in
% 'matlabpath' and the system variable 'path'. It searches for the file,
% name of which is in the input argument 'fname'. If a directory is found,
% the output argument pth is filled by path to the file name from the input
% argument, otherwise pth is empty.
% File names should have their extensions, but MATLAB m-files.
%
% Arguments:
%   fname   file name
%   pth     path to the fname
%
% Examples:
%   pth = ffpath('gswin32c.exe')
%   pth =
%   c:\Program Files\gs\gs8.60\bin\
%
%   pth = ffpath('hgrc')
%   pth =
%   C:\PROGRA~1\MATLAB\R2006b\toolbox\local

% Miroslav Balda
% miroslav AT balda DOT cz
% 2008-12-15    v 0.1   only for system variable 'path'
% 2008-12-20    v 1.0   for both 'path' and 'matlabpath'

% Brought here by Jay Dubb. In order to keep hmrMotionCorrectWavelet
% self-contained, copied ffpath to here.

if nargin<1
    error('The function requires one input argument (file name)')
end
pth = pwd;
if exist([pth '/' fname],'file')
    return
end % fname found in current dir

tp = matlabpath;
t  = 0;
if isunix() | ismac()
    I = [t, findstr(tp,':'), length(tp)+1];
elseif ispc()
    I = [t, findstr(tp,';'), length(tp)+1];
end
for k = 1:length(I)-1               %   search in path's directories
    pth = tp(I(k)+1:I(k+1)-1);
    % fprintf('%s\n', [pth '/' fname]);
    if exist([pth '/' fname],'file')
        return;
    end
end
t = 5;
pth = '';


function D = genscript(mode)

D = dot_pipeline_gen_init(mode);
if contains(mode,'-default')
    % Settings
    D{1,1}      = 'S.iqr        = 1.5;';

    % Check correspondence of fields
    dot_pipeline_gen_check(D, dot_preproc_motion_hmrwavelet('S'))

    % Function call
    D{end+1,1} = '';
    D{end+1,1} = 'D = dot_preproc_motion_hmrwavelet(S);';
end

