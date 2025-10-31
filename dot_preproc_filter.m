function D = dot_preproc_filter(S)

% dot_preproc_filter - Apply band-specific filter to data
%
% FORMAT: D = dot_preproc_filter(S)
%
% Inputs:
%   S                 - Settings structure with fields:
%       .band         - Filter band: 'low', 'high', 'bandpass', 'stop'
%       .freq         - Cutoff frequency (single value for 'low'/'high'; [low high] for 'bandpass'/'stop')
%       .type         - Filter type: 'but' (Butterworth), 'fir' (FIR)
%       .dir          - Filter direction: 'onepass', 'twopass'
%       .order        - Filter order (default: 5)
%       .modality     - Data modality to filter ('all' or specific name)
%
% Output:
%   D - Data structure with filtered data saved to D.Y
%
% Notes:
%   - Filters data using FieldTrip preprocessing functions.
%   - Modality can be set to filter only specific data types (e.g., 'nirs', 'phys').
%   - Use 'genscript' or 'S' mode to generate default settings or a script.


settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    D               = genscript(S);
    return
end

try S.band;      catch, S.band      = 'low';       end
try S.freq;      catch, S.freq      = 1;           end
try S.type;      catch, S.type      = 'but';       end
try S.dir;       catch, S.dir       = 'twopass';   end
try S.order;     catch, S.order     = 5;           end
try S.modality;  catch, S.modality  = 'all';       end

if settings_only
    D = gencode(S)';
    return
end

dot_banner('progress',mfilename)
D = dot_load(S);

for s = 1:numel(D.Y)
    % Get data
    %-------------------------------------------------------------------
    Y         = D.Y(s);
    [Y,mod]   = dot_struct_unflat(Y,'modality');
    fs        = 1./(Y.time(2) - Y.time(1));

    %-Check band
    %-------------------------------------------------------------------
    switch lower(S.band)

        case {'low','high'}
            if numel(S.freq)~=1
                error('Cutoff frequency should be a single number.');
            end

            if S.freq < 0 || S.freq > fs/2
                error('Cutoff must be > 0 & < half sample rate.');
            end

        case {'bandpass','stop'}
            if S.freq(1) < 0 || S.freq(2) > fs/2 || S.freq(1) > S.freq(2)
                error('Incorrect frequency band specification.');
            end

        otherwise
            error('Incorrect filter band.')
    end

    fprintf('%-40s: %30s\n',...
        ['Filter ' S.band ' (' S.type ', ' S.dir ')'],...
        ['[' num2str(S.freq) '] Hz']);

    if strcmp(S.modality,'all')
        modality = mod;
    else
        modality = S.modality;
    end

    if ~iscell(modality)
        modality = {modality};
    end

    % Loop over modalities
    %---------------------
    for m = 1:numel(modality)

        imod      = find(strcmp(mod,modality{m}));
        y         = Y(imod).y;


        %-Filter
        %===============================================================
        nchannels       = size(y,2);
        ignoreWarnings  = false;
        yf              = [];
        for j = 1:nchannels
            yf(:,j)         = preproc_filter(S, y(:,j)', fs, ignoreWarnings)';
            ignoreWarnings  = true;
        end

        Y(imod).y = yf;

    end

    % Save
    %===================================================================
    Y           = dot_struct_flat(Y);
    D.Y(s)      = Y;
end

D           = dot_save(D,S,'f');

dot_banner('complete',mfilename)
%=======================================================================
% function dat = spm_eeg_preproc_filter(S, dat, Fs, ignoreWarnings)
%=======================================================================
function dat = preproc_filter(S, dat, Fs, ignoreWarnings)

Fp  = S.freq;

if isequal(S.type, 'fir')
    type = 'fir';
else
    type = 'but';
end

N   = S.order;
dir = S.dir;

instabilityfix = 'reduce';

if nargin < 4, ignoreWarnings = false; end
if ignoreWarnings, ws = warning('off'); end

switch S.band
    case 'low'
        dat = ft_preproc_lowpassfilter(dat,Fs,Fp,N,type,dir,instabilityfix);
    case 'high'
        dat = ft_preproc_highpassfilter(dat,Fs,Fp,N,type,dir,instabilityfix);
    case 'bandpass'
        dat = ft_preproc_bandpassfilter(dat,Fs,Fp,N,type,dir,instabilityfix);
    case 'stop'
        dat = ft_preproc_bandstopfilter(dat,Fs,Fp,N,type,dir,instabilityfix);
end

if ignoreWarnings, warning(ws); end

function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

if contains(mode,'-default') || contains(mode,'-low')

    D{end+1,1}   = 'S.band     = ''low'';';
    D{end+1,1}   = 'S.freq     = 1;';
    D{end+1,1}   = 'S.type     = ''but'';';
    D{end+1,1}   = 'S.dir      = ''twopass'';';
    D{end+1,1}   = 'S.order    = 5;';
    D{end+1,1}   = 'S.modality = ''nirs'';';

elseif contains(mode,'-high')

    D{end+1,1}   = 'S.band     = ''high'';';
    D{end+1,1}   = 'S.freq     = 1/128;';
    D{end+1,1}   = 'S.type     = ''but'';';
    D{end+1,1}   = 'S.dir      = ''twopass'';';
    D{end+1,1}   = 'S.order    = 5;';
    D{end+1,1}   = 'S.modality = ''nirs'';';

end

D{end+1,1}   = '';
D{end+1,1}   = 'D = dot_preproc_filter(S);';

