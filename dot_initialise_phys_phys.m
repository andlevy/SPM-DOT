function [Y,phys] = dot_initialise_phys_phys(S)

filename            = cellstr(spm_select('FPList',S.phys.path,S.phys.expr));
nsessions           = numel(filename);

for s = 1:nsessions

    tmp                    = load(filename{s},'-mat');
    phys(s)                = dot_struct_init('phys');
    phys(s).original_file  = filename{s};

    phys(s)                = dot_struct_fill('phys',phys(s));

    % Initialise P (phys data)
    %--------------------------------------------------------------------------
    Y(s).y                 = tmp.d;
    Y(s).modality          = repelem({'phys'},size(tmp.d,2));
    Y(s).chnum             = 1:size(tmp.d,2);
    Y(s).chlabel           = tmp.chlabels;
    Y(s).chtype            = tmp.chlabels;
    Y(s).chbad             = false(1,size(tmp.d,2));
    Y(s).chdist            = cell(1,size(tmp.d,2));
    Y(s).chloc             = nan(3,size(tmp.d,2));
    Y(s).custom            = repelem({''},size(tmp.d,2));
    Y(s).time              = tmp.t(:);
    Y(s).units             = repelem({''},size(tmp.d,2));
    Y(s)                   = dot_struct_fill('Y',Y(s));

end