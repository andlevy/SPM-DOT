function D = dot_quality_review(S)

if ~isfield(S,'modality') && ~isfield(S,'process')
    error([mfilename ' requires specification of modality and process'])
end

[D,figs] = eval(['dot_review_' S.modality '_' S.type '(S);']);


% save figure
%--------------------------------------------------------------------------
if S.save


end

% close figure
%--------------------------------------------------------------------------
if S.close
    for f = 1:numel(figs)
        close(figs{f})
    end
end
