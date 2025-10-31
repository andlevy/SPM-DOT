function D = dot_glm_first_condition(S)

% dot_glm_first_condition - Prepare multicondition .mat files for GLM
%
% FORMAT: D = dot_glm_first_condition(S)
%
% Inputs:
%   S                   - Settings structure with fields:
%       .cond           - Condition specification. Currently only 
%                         'all' is supported (default = 'all').
%       .concatenate    - Boolean. If true, events across sessions are
%                         concatenated into a single multicond file
%                         (default = false).
%       .D              - Input dataset or struct for dot_load
%           .D.path     - Path to input GLM dataset
%           .D.expr     - Expression to match dataset file
%       .save.path      - Path to save multicond .mat files
%       .save.name      - Optional name for saved dataset (dot_save)
%       .save.prefix    - Optional prefix for output filename
%
% Output:
%   D - Updated data structure with:
%       D.glm.multicond.sess   = paths to multicond .mat files
%       D.glm.factors.sess     = corresponding event factors
%
% Notes:
%   - Function currently only supports `S.cond = 'all'`.  
%   - Each session produces a multicond_SessionXX.mat file unless
%     S.concatenate = true, in which case all sessions are merged into
%     one multicond_Session01.mat file with onsets shifted by session.
%   - The generated multicond files contain:
%         names, onsets, durations, pmod
%   - Output structure is also saved via dot_save.

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    D               = genscript(S);
    return
end

try S.conditions;           catch, S.conditions    = 'all';     end   % which conditions to export ('all' expected)
try S.concatenate;          catch, S.concatenate   = false;     end   % concat sessions into one multicond

if settings_only
    D = gencode(S)';
    return
end

dot_banner('progress',mfilename)

% Load up data
%--------------------------------------------------------------------------
D        = dot_load(S);

% Create multiconds structure
%--------------------------------------------------------------------------
try save_path = S.save_path; catch, save_path = D.glm.save_path; end
S.concatenate = S.concatenate | D.glm.concatenate;

if S.concatenate

    nScan       = D.glm.nScan;
    RT          = D.glm.RT;

end

events      = D.eventsinfo;
sess_shift  = 0;

if all(isfield(events,{'Onsets','Durations','Params'}))

    for s = 1:numel(events)

        if strcmp(S.conditions,'all')

            names       = cellstr(events(s).EventName);
            onsets      = events(s).Onsets;
            durations   = events(s).Durations;
            pmod        = events(s).Params;

            if S.concatenate

                if s == 1
                    onsets_cat = onsets;
                    durats_cat = durations;
                else
                    for o = 1:numel(onsets)
                        onsets_cat{o} = [onsets_cat{o}; onsets{o}+sess_shift];
                        durats_cat{o} = [durats_cat{o}; durations{o}];
                    end
                end

                sess_shift = sess_shift + nScan(s)*RT;
            else

                multicond_pths  = fullfile(save_path, ...
                    sprintf('multicond_Session%02d.mat',s));

                save(multicond_pths,"names","durations","onsets","pmod")

                D.glm.multicond.sess{s} = multicond_pths;
                D.glm.factors.sess{s}   = events(s).Factor;

            end
        end

        
    end

    if S.concatenate
        onsets      = onsets_cat;
        durations   = durats_cat;

        multicond_pths  = fullfile(save_path, ...
            sprintf('multicond_Session%02d.mat',1));

        save(multicond_pths,"names","durations","onsets","pmod")

        D.glm.multicond.sess{1} = multicond_pths;
        D.glm.factors.sess{1}   = events(1).Factor;
    end

else
    error('Event specification does not contain all necessary fields')
end

D                    = dot_save(D,S);
dot_banner('complete',mfilename)

function D = genscript(mode)

D = dot_pipeline_gen_init(mode);

if contains(mode,'-default')
    D{end+1,1}  = 'S.conditions    = ''all'';';
    D{end+1,1}  = 'S.concatenate   = true;';
end

D{end+1,1}   = '';
D{end+1,1}   = 'D = dot_glm_first_condition(S);';