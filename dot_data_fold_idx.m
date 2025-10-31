function idx = dot_data_fold_idx(S,slices)


fd  = fieldnames(S);

% check number of elements per field
%--------------------------------------------------------------------------
ne = [];
for e = 1:numel(fd)
    if ischar(S.(fd{e}))
        ne(e) = 1;
    else
        ne(e) = numel( S.(fd{e}) );
    end
end

if sum(ne > 1) > 1
    error('only one field can contain more than one element')
end



% Create search string for requested elements
%--------------------------------------------------------------------------
str = [];
for e = 1:numel(fd)

    if e > 1
        str = [str 'x'];
    end

    if ischar(S.(fd{e}))

        str = [str S.(fd{e}) ];

    else

        str_a =str;

        for f = 1:numel(S.(fd{e}))
            str_b{f} = [str_a S.(fd{e}){f}];
        end

        str = str_b;

    end

end

% idx  = find(strcmpi(slices,str));

idx = find(ismember(slices,str));