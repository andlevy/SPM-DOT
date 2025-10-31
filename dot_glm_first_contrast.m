function [D,SPM] = dot_glm_first_contrast(S)



% load(S.spm_path)
SPM         = dot_load(S.spm);
D           = dot_load(S);
xnames      = lower(SPM.xX.name);
contrast    = struct();


% Get regresssors contrasts
%--------------------------------------------------------------------------
if any(contains(xnames,'r_shortchannel_'))

    clname   = 'shortchannel';
    classstr = 'Short Channels';
    contrast = create_con(contrast,xnames,clname,classstr);
end

if any(contains(xnames,'r_cardiac_'))

    clname   = 'cardiac';
    classstr = 'Cardiac';
    contrast = create_con(contrast,xnames,clname,classstr);

end

if any(contains(xnames,'r_respiration_'))

    clname   = 'respiration';
    classstr = 'Respiration';
    contrast = create_con(contrast,xnames,clname,classstr);

end

if any(contains(xnames,'r_cardiacxrespiration_'))

    clname   = 'cardiacxrespiration';
    classstr = 'CardiacxRespiration';
    contrast = create_con(contrast,xnames,clname,classstr);

end

if any(contains(xnames,'r_movement_'))

    clname   = 'movement';
    classstr = 'Movement';
    contrast = create_con(contrast,xnames,clname);

end

contrast(1) = [];

% Create contrasts
%--------------------------------------------------------------------------
Ic = [];
for i = 1:numel(contrast)

    con       = contrast(i).vec;
    name      = contrast(i).name;
    STAT      = 'F';
    [c,I]     = spm_conman('ParseCon',con,SPM.xX.xKXs,STAT);
    if all(I)
        DxCon = spm_FcUtil('Set',name,STAT,'c',c,SPM.xX.xKXs);
        if isempty(SPM.xCon)
            SPM.xCon = DxCon;
        else
            SPM.xCon(end+1) = DxCon;
        end
        Ic = [Ic length(SPM.xCon)];
    end

    %-Estimate constrasts
    %----------------------------------------------------------------------
    if ~isempty(Ic)
        spm('FnBanner','spm_contrasts.m');
        SPM = spm_contrasts(SPM,Ic);
    end

      %-Residuals
    %----------------------------------------------------------------------
    if S.write_residuals
        VRes = spm_write_residuals(SPM,NaN);
    end

end

% haha = 1;
%     Fc = spm_FcUtil('Set', ['All but: ' SPM.xCon(iC).name], 'F', ...
%         'iX0', idxColumnsContrast, SPM.xX.xKXs);


function contrast = create_con(contrast,xnames,clname,classstr)

nx       = numel(xnames);
rnames   = xnames(contains(xnames,clname))';

type = 'R';

% Create 'All' contrast
%----------------------------------------------------------------------
contrast(end+1).vec  = Fcon_vec(xnames,['r_' clname]);
contrast(end).name   = [ type 'All ' classstr];

% Establish channel types and contrast
%----------------------------------------------------------------------
chnames      = unique(extractBetween(rnames,['r_' clname '_'],'_'),'stable');

% Establish transforms
%----------------------------------------------------------------------
for i = 1:numel(chnames)

    trnames   = unique(extractBetween(rnames,['r_' clname '_' chnames{i} '_'],'_'),'stable');
    ch_label  = chnames{i};

    % Establish levels
    %------------------------------------------------------------------
    for j = 1:numel(trnames)

        switch trnames{j}
            case 'component'

                str{1} = 'mode';

            case 'retroicor'

                str{1} = 'cos';
                str{2} = 'sin';

            case {'convolution','convolution(crf)','convolution(rrf)'}

                str{1} = 'tau';
        end


        levels = extractAfter(rnames,['r_' clname '_' chnames{i} '_' trnames{j} '_' str{1} '_']);
        levels(cellfun(@isempty,levels)) = [];

        tr_label = trnames{j};

        vec = {};
        for k = 1:numel(levels)
            template = {};
            for l = 1:numel(str)
                template{l}  = ['r_' clname '_' chnames{i} '_' trnames{j} '_' str{l} '_' levels{k}];
            end
            vec{k}    = Fcon_vec(xnames,template);

        end

        % Create accumulative contrast for the levels
        %------------------------------------------------------------------
        for v = 1:numel(vec)
            con         = zeros(nx);
            for w = 1:v
                con = con | vec{w};
                if w == 1
                    lvl_str    = num2str(w);
                else
                    lvl_str    = [lvl_str '&' num2str(w)];
                end
            end

            contrast(end+1).vec   = double(con);
            contrast(end).name    = [ type classstr ' ' ch_label ' ' tr_label ' (' lvl_str ')'];
        end

    end
end

function vec = Fcon_vec(xnames,cname)

nx          = numel(xnames);
con_zeros   = zeros(nx);
cols        = find(contains(xnames,cname));
idx         = sub2ind([nx nx],cols,cols);
vec         = con_zeros;
vec(idx)    = 1;

