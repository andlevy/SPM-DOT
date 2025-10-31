function D = dot_quality_mark_channel(S)

% Load Data
%--------------------------------------------------------------------------
D           = dot_load(S);

switch S.mode

    case 'file'

        load(spm_select('FPList',S.file.path,S.file.expr))

        mods        = fieldnames(BAD);
        [Y,folds]   = dot_struct_unflat(D.Y,'modality');

        for m = 1:numel(mods)

            n       = find(strcmpi(folds,mods{m}));
            field   = fieldnames(BAD.(mods{m}));

            if numel(field) > 1
                error('Only one field to identify channels can be used')
            end


            % if isa(Y(n).(field{1}),'double')
            Y(n).chbad = Y(n).chbad | ismember(Y(n).(field{1}),BAD.(mods{m}).(field{1}));
            % else
            %     Y(n).chbad = Y(n).chbad | ismember(Y(n).(field{1}),BAD.(mods{m}).(field{1}));
            % end

            Y(n).chbad = double(Y(n).chbad);
        end

    case 'clear'

    case 'decision'


end

Y           = dot_struct_flat(Y);
D.Y         = Y;
D           = dot_save(D,S,'b');
