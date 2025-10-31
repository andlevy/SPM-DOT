function D = dot_preproc_respire_metrics(S)

% Welcome
%--------------------------------------------------------------------------
dot_banner('progress',mfilename)

% Load Data
%--------------------------------------------------------------------------
D = dot_load(S);

for m = 1:numel(S.metric)

    M       = S.metric{m};
    M.D     = D;
    process = M.process;
    D       = eval(['dot_preproc_respire_metrics_' process '(M)']);

end

% Save
%--------------------------------------------------------------------------
D = dot_save(D,S,'r');

% Goodbye
%--------------------------------------------------------------------------
dot_banner('progress',mfilename)