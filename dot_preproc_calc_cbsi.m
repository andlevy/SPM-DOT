function D = dot_preproc_calc_cbsi(S)

% dot_preproc_calc_cbsi - Perform correlation-based signal improvement (CBSI)
%
% FORMAT: D = dot_preproc_calc_cbsi(S)
%
% Inputs:
%   S                   - Settings structure with fields:
%       .preproc        - Cell array specifying preprocessing steps to apply
%                         to HbO and HbR data before CBSI computation.
%                         Each cell defines a preprocessing stage.
%
% Output:
%   D                   - Updated data structure:
%       D.Y             - Contains original data and CBSI-enhanced data.
%       D.nirs.mode     - Set to 'conc' indicating concentration mode.
%       D.nirs.nchromo  - Number of chromophores (4: HbO, HbR, HbT, CBSI).
%       D.nirs.chromlabels - Cell array of chrom labels {'HbO','HbR','HbT','CBSI'}.
%
% Notes:
%   - CBSI (Correlation-based Signal Improvement) reduces motion artifacts
%     in NIRS data (Cui et al., 2010).
%   - Requires input data D with NIRS in concentration mode.
%   - Optional preprocessing of HbO and HbR data using dot_preproc.
%   - Adds CBSI as a new channel type labeled 'CBSI'.
%   - Throws an error if input data is not in concentration mode.

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S = [];
    settings_only = true;
elseif ischar(S) && contains(S,'genscript')
    D = genscript(S);
    return
end

try S.preproc; catch
    S.preproc{1}.filter.band    = 'low';
    S.preproc{1}.filter.freq    = 1;
    S.preproc{1}.filter.order   = 5;
    S.preproc{1}.filter.type    = 'but';
    S.preproc{1}.filter.dir     = 'twopass';
    S.preproc{2}.filter.band    = 'high';
    S.preproc{2}.filter.freq    = 1/128;
    S.preproc{2}.filter.order   = 5;
    S.preproc{2}.filter.type    = 'but';
    S.preproc{2}.filter.dir     = 'twopass';
end

if settings_only
    D = gencode(S)';
    return
end
dot_banner('progress',mfilename)
D = dot_load(S);

% Get nirs data
%-----------------------------------------------------------------------
for s = 1:numel(D.Y)

    % Check data is suitable
    %-----------------------------------------------------------------------
    if ~strcmpi(D.modalityinfo.nirs(s).mode,'conc')
        error([mfilename ' is only suitable for concentration data'])
    end

    Y              = D.Y(s);
    [Y,chrm]       = dot_struct_unflat(Y,{'modality','chtype'});

    % Get HbO & HbR data
    %------------------
    ihbo    = find(strcmpi(chrm,'nirsxhbo'));
    ihbr    = find(strcmpi(chrm,'nirsxhbr'));
    inirs   = find(contains(chrm,'nirs'));
    iother  = find(~contains(chrm,'nirs'));

    HBO     = Y(ihbo).y;
    HBR     = Y(ihbr).y;
    t       = Y(ihbo).time;

    % Preprocess data
    %-------------------------------------------------------------------
    if isfield(S,'preproc') && ~isempty(S.preproc{1})
        HBO = dot_preproc(S,HBO,t);
        HBR = dot_preproc(S,HBR,t);
    end

    % Calculate cbsi
    %-------------------------------------------------------------------
    nchannels = size(HBO,2);
    CBSI      = [];
    for i = 1:nchannels % Channels

        dc_oxy    = squeeze(HBO(:,i)-mean(HBO(:,i),1));
        dc_deoxy  = squeeze(HBR(:,i)-mean(HBR(:,i),1));
        sd_oxy    = std(dc_oxy,0,1);
        sd_deoxy  = std(dc_deoxy,0,1);
        alfa      = sd_oxy/sd_deoxy;
        CBSI(:,i) = 0.5*(dc_oxy-alfa*dc_deoxy);
        % dcCbsi_HBR(:,idx_ch) = -(1/alfa)*dcCbsi_HBO(:,idx_ch);

    end

    i               = numel(Y);
    Y(i+1)          = Y(ihbo);
    Y(i+1).y        = CBSI;
    Y(i+1).chtype   = repmat({'CBSI'},1,nchannels);

    Ysort           = [inirs i+1 iother];
    Y               = Y(Ysort);
    Y               = dot_struct_flat(Y);

    % Package
    %-------------------------------------------------------------------
    D.Y(s)                  = Y;
    D.nirs(s).mode          = 'conc';
    D.nirs(s).nchromo       = 4;
    D.nirs(s).chromlabels   = {'HbO','HbR','HbT','CBSI'};

end



dot_banner('complete',mfilename)


function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

if contains(mode,'-default')

    D{1,1}      = 'S.preproc{1}.filter.band    = ''low'';';
    D{end+1,1}  = 'S.preproc{1}.filter.freq    = 1;';
    D{end+1,1}  = 'S.preproc{1}.filter.order   = 5;';
    D{end+1,1}  = 'S.preproc{1}.filter.type    = ''but'';';
    D{end+1,1}  = 'S.preproc{1}.filter.dir     = ''twopass'';';
    D{end+1,1}  = 'S.preproc{2}.filter.band    = ''high'';';
    D{end+1,1}  = 'S.preproc{2}.filter.freq    = 1/128;';
    D{end+1,1}  = 'S.preproc{2}.filter.order   = 5;';
    D{end+1,1}  = 'S.preproc{2}.filter.type    = ''but'';';
    D{end+1,1}  = 'S.preproc{2}.filter.dir     = ''twopass'';';

end

D{end+1,1}  = '';
D{end+1,1}  = 'D = dot_preproc_calc_cbsi(S);';

