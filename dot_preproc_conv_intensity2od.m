function D = dot_preproc_conv_intensity2od(S) %dod, SD, ppf)

% dot_preproc_conv_intensity2od - Convert raw intensity data to optical density
%
% FORMAT: D = dot_preproc_conv_intensity2od(S)
%
% Inputs:
%   S               - Settings structure with fields:
%       .D.path     - Path to file containing raw intensity NIRS data
%       .D.expr     - Expression to select intensity dataset
%
% Output:
%   D               - Structure with updated data:
%                       - D.Y contains log-transformed optical density values
%                       - D.nirs.mode set to 'od'
%
% Notes:
%   - Assumes raw data is in 'intensity' mode; throws error if otherwise.
%   - Applies conversion: OD = -log(raw / mean(raw))
%   - Units for each channel are set to 'OD (a.u.)'
%   - Logs a warning if any value post-transformation is zero or negative.
%   - To return just the default settings, call with 'S' as input.


settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    D               = genscript(S);
    return
end


if settings_only
    D = gencode(S)';
    return
end

dot_banner('progress',mfilename)

% Load
%--------------------------------------------------------------------------
D = dot_load(S);

% Check data is suitable
%--------------------------------------------------------------------------
if ~strcmpi(D.modalityinfo.nirs(1).mode,'intensity')
    error([mfilename ' is only suitable for intensity data'])
end

% Get nirs data
%--------------------------------------------------------------------------
for s = 1:numel(D.Y)

    Y           = D.Y(s);
    [Y,mod]     = dot_struct_unflat(Y,'modality');
    imod        = find(strcmp(mod,'nirs'));
    y           = Y(imod).y;

    % Convert to dod
    %--------------------------------------------------------------------------
    dm       = mean(abs(y),1);
    nTpts    = size(y,1);
    y        = -log(abs(y)./(ones(nTpts,1)*dm));

    % Package
    %--------------------------------------------------------------------------
    if ~isempty(find(y(:)<=0))
        warning( 'WARNING: Some data points in d are zero or negative.' );
    end


    Y(imod).y     = y;
    Y(imod).units = repmat({'OD (a.u.)'},1, ...
        D.modalityinfo.nirs(s).nchannels*D.modalityinfo.nirs(s).nlambda);
    D.modalityinfo.nirs(s).mode   = 'od';

    Y             = dot_struct_flat(Y);

    dot_struct_check(Y,'Y')
    D.Y(s)           = Y;
end

dot_banner('complete',mfilename)

function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

if contains(mode,'-default')

    % Check field compatibility
    %------------------------------------------------------------------
    dot_pipeline_gen_check(D, dot_preproc_conv_intensity2od('S'))

    % Function call and output
    %------------------------------------------------------------------
    D{end+1,1} = '';
    D{end+1,1} = 'D = dot_preproc_conv_intensity2od(S);';
    
end



