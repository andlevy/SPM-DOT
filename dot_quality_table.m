function Q = dot_quality_table(S,Y,fold,slice)


switch S.mode

    case 'init'

        T       = table;
        T.ChNum = spm_vec(unique(extractfield(Y,'chnum')));
        n       = length(X{1});

        for t = 1:numel(S.vars_sname)
            T.(S.vars_sname{t}) = repmat(x{1},n,1);
        end       
        
        Q.T     = cell2table(X,'VariableNames',{'Ch.','1Hz','WL','HF'});
        Q.fold  = fold;
        Q.slice = slice;
        Q.html  = [];
        % D.qualityinfo.(S.qualityinfo).T = T;

    case 'get'


    case 'set'

end
