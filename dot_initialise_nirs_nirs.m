function [Y,nirs] = dot_initialise_nirs_nirs(S)

filename            = cellstr(spm_select('FPList',S.nirs.path,S.nirs.expr));
nsessions           = numel(filename);

for s = 1:nsessions

    tmp                    = load(filename{s},'-mat');

    nirs(s)                = dot_struct_init('nirs');
    nirs(s).original_file  = filename{s};
    nirs(s).mode           = 'intensity';
    nirs(s).nlambda        = length(tmp.SD.Lambda);
    nirs(s).nchannels      = size(tmp.d,2)/nirs(s).nlambda;
    nirs(s).lambdalabels   = arrayfun(@num2str,tmp.SD.Lambda, 'UniformOutput', false);
    nirs(s).SD             = tmp.SD;
    nirs(s)                = dot_struct_fill('nirs',nirs(s));

    % Initialise N (nirs data)
    %----------------------------------------------------------------------
    Y(s).y                 = tmp.d;
    Y(s).modality          = repelem({'nirs'},size(tmp.d,2));
    Y(s).chnum             = sort(repmat(1:nirs(s).nchannels,1,nirs(s).nlambda));
    Y(s).chtype            = reshape(repmat(nirs(s).lambdalabels, 1, size(tmp.d, 2)/length(tmp.SD.Lambda)), 1, []);
    Y(s).chlabel           = arrayfun(@(num, type) sprintf('CH%d(%s)', num, char(type)), Y(s).chnum, Y(s).chtype, 'UniformOutput', false);
    Y(s).chbad             = false(1,size(tmp.d,2));
    Y(s).chdist            = repelem({'long'},size(tmp.d,2));%cell(1,size(tmp.d,2));
    Y(s).chloc             = nan(3,size(tmp.d,2));
    Y(s).custom            = repelem({''},size(tmp.d,2));
    Y(s).time              = tmp.t;
    Y(s).units             = repelem({'mV'},size(tmp.d,2));
    Y(s)                   = dot_struct_fill('Y',Y(s));

end
