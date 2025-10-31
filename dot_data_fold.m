function [Y,folds,slices] = dot_data_fold(Y,S)

flds        = fieldnames(S);


[Y,slices]  = dot_struct_unflat(Y, flds);

if numel(flds) > 1

    folds = flds{1};
    for f = 2:numel(flds)
        folds = [folds 'x' flds{f}];
    end

else

    folds = flds;

end

