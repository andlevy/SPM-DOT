function [S,SPM] = dot_glm_second_tsnr(S)

nSub  = numel(S.SPM);


% Collate tSNR contrasts
%--------------------------------------------------------------------------
T = [];

for s = 1:nSub

    load(S.SPM{s})

    type  = extractfield(SPM.Vtsnr,'descrip');
    i    = find(strcmpi(type,'tsnr_ratio'));

    name      = extractfield(SPM.Vtsnr,'fname');
    name      = name(i);
    [~,name]  = fileparts(name);

    if s == 1

        pname = name;

    else

        assert(isequal(name,pname),'mismatch in tSNR contrasts')

    end

    V        = SPM.Vtsnr(i);
    T(:,:,s) = spm_data_read(V);

end


% Grand Average
%--------------------------------------------------------------------------
GT      = mean(T,3,'omitnan');

% create SPM structure for group level analysis
%--------------------------------------------------------------------------
SPM     = struct;
SPM.swd = S.save_dir;

if ~exist(SPM.swd,'dir')
    mkdir(SPM.swd)
end

% Write volumes
%--------------------------------------------------------------------------
for w = 1:size(GT,2)
    
    path = fullfile(S.save_dir, 'tSNR');
    
    if ~exist(path,'dir')
        mkdir(path)
    end

    file = fullfile(path, [pname{w} '.gii']);

    Vsnr = deal(struct(...
        'fname',    file,...
        'dim',      [size(GT,1) ,1],...
        'dt',       [spm_type('float64') spm_platform('bigend')],...
        'mat',      eye(4),...
        'pinfo',    [1 0 0]',...
        'descrip',  'tSNR_ratio'));

    Vsnr   = spm_data_hdr_write(Vsnr);
    Vsnr   = spm_data_write(Vsnr,GT(:,w));
    SPM    = append_volume(SPM,Vsnr);

end

% Save SPM
%--------------------------------------------------------------------------
save(fullfile(SPM.swd,'SPM.mat'),'SPM')

function SPM = append_volume(SPM,V)

if ~isfield(SPM,'Vtsnr')

    i = 1;

else

    fname   = extractfield(SPM.Vtsnr,'fname');
    i       = find(ismember(fname,V.fname));
    if isempty(i)
        i   = numel(SPM.Vtsnr)+1;
    end

end

SPM.Vtsnr(i) = V;
