function D = dot_preproc_conv_od2conc(S)
% dot_preproc_conv_od2conc - Convert Optical Density to Hemoglobin Concentrations
%
% FORMAT: D = dot_preproc_conv_od2conc(S)
%
% Inputs:
%   S                   - Settings structure with fields:
%       .DPF            - Partial pathlength factor vector (e.g., [6 6]). Must match number of wavelengths.
%
% Outputs:
%   D                   - Updated data structure with nirs mode set to 'conc' and
%                         concentrations in Y (HbO, HbR, HbT) with proper channel labels.
%
% Notes:
%   - This function converts optical density (OD) data to hemoglobin concentrations
%     using extinction coefficients and partial pathlength factors.
%   - Input data must be in OD mode; use dot_load to load data with .nirs.mode='od'.
%   - Output includes hemoglobin concentrations (μM) for each channel.
%   - Use 'settings' as input to return default settings structure.

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S = [];
    settings_only = true;
elseif ischar(S) && contains(S,'genscript')
    D = genscript(S);
    return
end

try S.DPF;                   catch, S.DPF = [6 6];                end % Default partial pathlength factor

if settings_only
    D = gencode(S)';
    return
end

dot_banner('progress',mfilename)
% Load
%--------------------------------------------------------------------------
D = dot_load(S);

% Get nirs data
%--------------------------------------------------------------------------
for s = 1:numel(D.Y)

    % Check data is suitable
    %----------------------------------------------------------------------
    if ~strcmpi(D.modalityinfo.nirs(s).mode,'od')
        error([mfilename ' is only suitable for optical density data'])
    end

    Y       = D.Y(s);
    [Y,mod] = dot_struct_unflat(Y,'modality');
    imod    = find(strcmp(mod,'nirs'));
    % Y       = D.Y;
    % [y,idx] = dot_getdata(Y,'modality','nirs');

    ppf  = S.DPF;
    dod  = Y(imod).y;
    SD   = D.modalityinfo.nirs.SD;
    nWav = D.modalityinfo.nirs.nlambda;
    ml   = SD.MeasList;

    % Convert
    %----------------------------------------------------------------------
    if length(ppf)~=nWav
        errordlg('The length of PPF must match the number of wavelengths in SD.Lambda');
        dc = zeros(size(dod,1),3,length(find(ml(:,4)==1)));
        return
    end

    nTpts = size(dod,1);
    e     = GetExtinctions( SD.Lambda );

    if ~isfield(SD,'SpatialUnit')
        e = e(:,1:2) / 10; % convert from /cm to /mm
    elseif strcmpi(SD.SpatialUnit,'mm')
        e = e(:,1:2) / 10; % convert from /cm to /mm
    elseif strcmpi(SD.SpatialUnit,'cm')
        e = e(:,1:2) ;
    end
    einv = inv( e'*e )*e';
    lst  = find( ml(:,4)==1 );

    dc = zeros(size(dod,1),2,length(find(ml(:,4)==1)));
    for idx = 1:length(lst)
        idx1        = lst(idx);
        idx2        = find( ml(:,4)>1 & ml(:,1)==ml(idx1,1) & ml(:,2)==ml(idx1,2) );
        rho         = norm(SD.SrcPos(ml(idx1,1),:)-SD.DetPos(ml(idx1,2),:));
        dc(:,:,idx) = ( einv * (dod(:,[idx1 idx2'])./(ones(nTpts,1)*rho*ppf))' )';
    end
    dc(:,3,:) = dc(:,1,:) + dc(:,2,:);
    dc        = reshape(dc,size(dc,1),[]);

    % Package
    %----------------------------------------------------------------------
    D.modalityinfo.nirs(s).mode          = 'conc';
    D.modalityinfo.nirs(s).nchrom        = 3;
    D.modalityinfo.nirs(s).chromlabels   = {'HbO','HbR','HbT'};

    chnum_orig           = Y(imod).chnum;
    chnum_uni            = unique(chnum_orig);
    chnum_new            = sort(repmat(1:D.modalityinfo.nirs(s).nchannels,1,D.modalityinfo.nirs(s).nchrom));
    [~, chnum_idx]       = ismember(chnum_uni, chnum_orig);

    Y(imod).y            = dc;
    Y(imod).modality     = repelem({'nirs'},D.modalityinfo.nirs(s).nchannels*D.modalityinfo.nirs(s).nchrom);
    Y(imod).chnum        = chnum_new;
    Y(imod).chtype       = reshape(repmat(D.modalityinfo.nirs(s).chromlabels ,1,D.modalityinfo.nirs(s).nchannels),1,[]);
    Y(imod).units        = repelem({'\muM'},D.modalityinfo.nirs(s).nchannels*D.modalityinfo.nirs(s).nchrom);
    Y(imod).chlabel      = arrayfun(@(num, type) sprintf('CH%d(%s)', num, char(type)), Y.chnum, Y.chtype, 'UniformOutput', false);
    Y(imod).chloc       =  Y(imod).chloc(:,chnum_idx(chnum_new));
    Y(imod).chdist       = Y(imod).chdist(chnum_idx(chnum_new));
    Y(imod).chbad        = Y(imod).chbad(chnum_idx(chnum_new));
    Y(imod).custom       = Y(imod).custom(chnum_idx(chnum_new));

    Y                    = dot_struct_flat(Y);
    D.Y(s)               = Y;




end

dot_banner('progress',mfilename)

function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

if contains(mode,'-default')

    % Check field compatibility
    %------------------------------------------------------------------
    dot_pipeline_gen_check(D, dot_preproc_conv_od2conc('S'))

    % Function call and output
    %------------------------------------------------------------------
    D{end+1,1} = '';
    D{end+1,1} = 'D = dot_preproc_conv_od2conc(S);';

end

