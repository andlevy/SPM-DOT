function R = dot_orth_2(X, R)
% Orthogonalize R against X (remove effects of X from each column of R)
% FORMAT R = spm_orth(X, R, OPT)
%
% X   - matrix (basis functions to regress out from R)
% R   - matrix (regressors to orthogonalize against X)
% OPT - currently unused (kept for compatibility)
%
% Orthogonalize each column of R against X by regressing out X
% No serial orthogonalization is applied to X or R
%
%__________________________________________________________________________
% Modified from Karl Friston's original spm_orth
% Copyright (C) 2002-2022 Wellcome Centre for Human Neuroimaging

%-Default
%--------------------------------------------------------------------------
%-Orthogonalize R against X (remove effects of X from each column of R)
%--------------------------------------------------------------------------
sw = warning('off','all');

if nargin >= 2 && ~isempty(R) && ~isempty(X)
    % Remove effects of X from each column of R
    for i = 1:size(R, 2)
        R(:,i) = R(:,i) - X*(pinv(X)*R(:,i));
    end
end

warning(sw);
end
