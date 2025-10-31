
function G = dot_pipeline_gen_init(mode, level)
% DOT_PIPELINE_GEN_INIT  Generate script lines for subject or group initialisation.
%
% Usage:
%   G = dot_pipeline_gen_init(mode)               % defaults to level = 1
%   G = dot_pipeline_gen_init(mode, level)        % level = 1 (single subject) or 2 (group)
%
% Behaviour:
%   - If contains(mode,'-first') and level == 2:
%       Prompts once for a representative file, infers folder and filename
%       template, and generates:
%           for iS = 1:nSub
%               SubID           = extractAfter(SDirs{iS}, 'Subject');
%               S.D{iS}.path    = fullfile(SDirs{iS}, '<folder>');
%               S.D{iS}.expr    = ['^<prefix>' SubID '<suffix>'];
%           end
%     Only one prompt is needed because SDirs handles subject-relative paths.
%
%   - Otherwise, preserves single-subject behaviour (level ~= 2).

if nargin < 2, level = 1; end

G = {'S               = [];'};
isFirst  = contains(mode,'-first');

if isFirst && level == 2

    % --- Group-level initialisation: prompt once, generalise over subjects ---
    % Choose a representative pattern to prompt for
    if contains(mode,'nirs')
        pat = '*nirsdot_Sub*.mat'; msg = 'Select a representative NIRS file containing "nirsdot_Sub"';
    elseif contains(mode,'phys')
        pat = '*physdot_Sub*.mat'; msg = 'Select a representative PHYS file containing "physdot_Sub"';
    else
        pat = '*dot_Sub*.mat';     msg = 'Select a representative file containing "dot_Sub"';
    end

    [file, path] = uigetfile(pat, msg);
    [folder, prefix, suffix] = i_folder_and_template(file, path);

    % Emit the loop that covers all subjects
    G{end+1,1} = 'for iS = 1:nSub';
    G{end+1,1} = '    SubID           = extractAfter(SDirs{iS}, ''Subject'');';
    G{end+1,1} = sprintf('    S.D{iS}.path    = fullfile(SDirs{iS},''%s'');', folder);
    G{end+1,1} = sprintf('    S.D{iS}.expr    = [''^%s'' SubID ''%s''];', prefix, suffix);
    G{end+1,1} = 'end';

elseif isFirst && level == 1

    % --- Single-subject initialisation ---
    wantNIRS = contains(mode,'nirs');
    wantPHYS = contains(mode,'phys');

    if wantNIRS && wantPHYS
        idx = 1;
        if wantNIRS
            [file, path] = uigetfile('*nirsdot_Sub*.mat','Select a NIRS file containing "nirsdot_Sub"');
            [folder, expr] = i_folder_and_expr_single(file, path);
            G{end+1,1} = sprintf('S.D{%d}.path        = fullfile(SDirs{iS},''%s'');', idx, folder);
            G{end+1,1} = sprintf('S.D{%d}.expr        = ''%s'';', idx, expr);
            idx = idx + 1;
        end

        if wantPHYS
            [file, path] = uigetfile('*physdot_Sub*.mat','Select a PHYS file containing "physdot_Sub"');
            [folder, expr] = i_folder_and_expr_single(file, path);
            G{end+1,1} = sprintf('S.D{%d}.path        = fullfile(SDirs{iS},''%s'');', idx, folder);
            G{end+1,1} = sprintf('S.D{%d}.expr        = ''%s'';', idx, expr);
        end
    else

        if contains(mode,'nirs')
            pat = '*nirsdot_Sub*.mat'; msg = 'Select a representative NIRS file containing "nirsdot_Sub"';
        elseif contains(mode,'phys')
            pat = '*physdot_Sub*.mat'; msg = 'Select a representative PHYS file containing "physdot_Sub"';
        else
            pat = '*dot_Sub*.mat';     msg = 'Select a representative file containing "dot_Sub"';
        end

        [file, path]   = uigetfile(pat,'Select a file containing "dot_Sub"');
        [folder, expr] = i_folder_and_expr_single(file, path);
        G{end+1,1}     = sprintf('S.D.path        = fullfile(SDirs{iS},''%s'');', folder);
        G{end+1,1}     = sprintf('S.D.expr        = ''%s'';', expr);
    end

    G{end+1,1} = 'S.SubID                 = SubID;';
    G{end+1,1} = sprintf('S.save.path     = fullfile(SDirs{iS},''%s'');', folder);

else

    G{end+1,1} = 'S.D                  = D;';
    G{end+1,1} = 'S.SubID              = SubID;';
end
end

% ============== Helpers ==============

function [folder, prefix, suffix] = i_folder_and_template(file, path)
% Extract task folder and split filename around "Sub<digits>" to build a template.
tok = regexp(path, 'Subject\d+[\\/]+([^\\/]+)[\\/]', 'tokens', 'once');
assert(~isempty(tok), 'Could not parse task folder from path: %s', path);
folder = tok{1};

% Split once at Sub<digits>
m = regexp(file, '^(.*)Sub\d+(.*)$', 'tokens', 'once');

if isempty(m)
    % Fallback to a generic template
    prefix = 'dot_Sub'; suffix = '.mat';
else
    prefix = [m{1} 'Sub'];  % includes anything before "Sub"
    suffix = m{2};  % includes anything after the subject digits
end
end

function [folder, expr] = i_folder_and_expr_single(file, path)
% Single-subject expr pattern (regex) using "Sub.*" generalisation.
tok = regexp(path, 'Subject\d+[\\/]+([^\\/]+)[\\/]', 'tokens', 'once');
assert(~isempty(tok), 'Could not parse task folder from path: %s', path);
folder = tok{1};
expr   = ['^' regexprep(file, 'Sub\d+', 'Sub.*')];
end





%
% if nargin <2 || isempty(level)
%     level = 1;
% end
%
% G{1,1}     = 'S               = [];';
%
% if contains(mode,'-first')
%
%     if contains(mode,'nirs') || contains(mode,'phys')
%         idx = 1;
%         if contains(mode,'nirs')
%
%             [file, path]    = uigetfile('*nirsdot_Sub*.mat', 'Select a NIRS file containing "nirsdot_Sub"');
%             folder          = regexp(path, 'Subject\d+\\([^\\]+)\\', 'tokens');
%             folder          = folder{1}{1};
%             expr            = ['^'  regexprep(file, 'Sub\d+', 'Sub.*')];
%
%             if contains(mode,'phys')
%                 G{end+1,1}      = ['S.D{' num2str(idx) '}.path        = fullfile(SDirs{iS},''' folder ''');'];
%                 G{end+1,1}      = ['S.D{' num2str(idx) '}.expr        = ''' expr ''';'];
%             else
%                 G{end+1,1}      = ['S.D.path        = fullfile(SDirs{iS},''' folder ''');'];
%                 G{end+1,1}      = ['S.D.expr        = ''' expr ''';'];
%             end
%
%             idx = idx +1;
%         end
%
%         if contains(mode,'phys')
%
%             [file, path]    = uigetfile('*physdot_Sub*.mat', 'Select a PHYS file containing "physdot_Sub"');
%             folder          = regexp(path, 'Subject\d+\\([^\\]+)\\', 'tokens');
%             folder          = folder{1}{1};
%             expr            = ['^'  regexprep(file, 'Sub\d+', 'Sub.*')];
%
%             if contains(mode,'nirs')
%                 G{end+1,1}      = ['S.D{' num2str(idx) '}.path        = fullfile(SDirs{iS},''' folder ''');'];
%                 G{end+1,1}      = ['S.D{' num2str(idx) '}.expr        = ''' expr ''';'];
%             else
%                 G{end+1,1}      = ['S.D.path        = fullfile(SDirs{iS},''' folder ''');'];
%                 G{end+1,1}      = ['S.D.expr        = ''' expr ''';'];
%             end
%
%             idx = idx +1;
%         end
%
%     else
%
%         [file, path]    = uigetfile('*dot_Sub*.mat', 'Select a file containing "dot_Sub"');
%         folder          = regexp(path, 'Subject\d+\\([^\\]+)\\', 'tokens');
%         folder          = folder{1}{1};
%         expr            = ['^'  regexprep(file, 'Sub\d+', 'Sub.*')];
%         G{end+1,1}      = ['S.D.path        = fullfile(SDirs{iS},''' folder ''');'];
%         G{end+1,1}      = ['S.D.expr        = ''' expr ''';'];
%
%     end
%
%
%
%     G{end+1,1} = ['S.SubID         = SubID;'];
%     G{end+1,1} = ['S.save.path     = fullfile(SDirs{iS},''' folder ''');'];
%
% else
%
%     G{end+1,1} = 'S.D                  = D;';
%     G{end+1,1} = 'S.SubID              = SubID;';
%
% end
%
%
%
