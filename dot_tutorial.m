function dot_tutorial(tutName)

TutorialList = {
    'Session1o', 'giv_dot_tutorial_session_1_preprocessing_old.html'
    'Session1', 'giv_dot_tutorial_session1.html'
    'Session2o', 'giv_dot_tutorial_session_2_glm_old.html'
    'Session2', 'giv_dot_tutorial_session_2.html'
    'NIMCO',    'NIMCO_summary.html'
    };

if nargin <1 || isempty(tutName) || strcmpi(tutName,'list')
    fprintf('Available tutorials:\n');
    fprintf('%s\n',TutorialList{:,1})
    return
end

idx = find(strcmpi(TutorialList(:,1),tutName));
if isempty(idx)
    error(['Tutorial names not recognised. Use dot_tutorial(''list'') ' ...
        'for availbale tutorials'])
end

% web(fullfile(dot_paths('dir'),'tutorial',TutorialList{idx,2}),'-new')
web(fullfile(dot_paths('dir'),'tutorial',TutorialList{idx,2}), '-browser','-new')