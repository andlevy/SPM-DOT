function D = dot_preproc_downsample(S)

% dot_preproc_downsample - Downsample data to a lower sampling rate
%
% FORMAT: D = dot_preproc_downsample(S)
%
% Inputs:
%   S                - Settings structure with fields:
%       .method      - Resampling method ('resample' [default], 'decimate', 'downsample', 'fft')
%       .fsample_new - Target sampling frequency in Hz (must be lower than original rate)
%
% Outputs:
%   D               - Updated data structure with:
%                       - Y.y downsampled to new frequency
%                       - Y.time adjusted accordingly
%                       - Saved file (if S.D is filename)
%
% Notes:
%   - Uses FieldTrip’s ft_preproc_resample or equivalent for resampling.
%   - Handles floating-point original sampling frequencies by rounding.
%   - If 'settings' is passed as input, returns only default settings structure.
%   - Assumes dot_load and dot_save handle I/O for your data.

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    D               = genscript(S);
    return
end

try S.D;             catch, S.D            = '';               end
try S.method;        catch, S.method       = 'resample';       end
try S.fsample_new;   catch, S.fsample_new  = 1;                end
try S.prefix;        catch, S.prefix       = 'd';              end

if settings_only
    D = gencode(S)';
    return
end

dot_banner('progress',mfilename)
D        = dot_load(S);

% Load up data
%--------------------------------------------------------------------------
for s = 1:numel(D.Y)
    Y        = D.Y(s);
    t        = Y.time;
    fs       = 1./(t(2)-t(1));
    nsamples = size(Y.y,1);

    % This is to handle non-integer sampling rates up to a reasonable precision
    P           = round(100*S.fsample_new)/100;
    Q           = round(100*fs)/100;

    %-First pass: Determine new D.nsamples
    %==========================================================================
    tr            = ft_preproc_resample(t, Q, P,S.method);
    nsamples_new  = length(tr);
    fsample_new   = (nsamples_new/nsamples)*fs;

    if abs(S.fsample_new - fsample_new)<=0.01
        fsample_new = S.fsample_new;
    else
        fsample_new = round(100*fsample_new)/100;
    end

    fprintf('%-40s: %30s\n','Sampling frequency',[num2str(fs),'Hz']); %-#
    fprintf('%-40s: %30s\n','Resampling frequency',[num2str(fsample_new),'Hz']); %-#


    ynew            = ft_preproc_resample(Y.y', Q, P, S.method)';
    tr              = (0:(size(ynew,1)-1))*1./fsample_new;

    Y.y             = ynew;
    Y.time          = tr(:);
    D.Y(s)          = Y;
end
D               = dot_save(D,S,'d');

dot_banner('complete',mfilename)                      %-#

function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

if contains(mode,'-default')

    D{end+1,1} = 'S.method       = ''resample'';';
    D{end+1,1} = 'S.fsample_new  = 1;';

end

% dot_pipeline_gencheck(D, dot_preproc_downsample('S'));

D{end+1,1} = '';
D{end+1,1} = 'D              = dot_preproc_downsample(S);';

