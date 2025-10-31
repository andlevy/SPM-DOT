function D = dot_rename(S)

% dot_rename: Rename saved dataset files with user-specified prefix
%
% FORMAT: D = dot_rename(S)
%
% INPUTS
%   S.rename   - string to prepend to file type ('nirs','phys','merge')
%
% OUTPUT
%   D          - dataset structure with updated save.name
%
% Example:
%   S.rename = 'processed';
%   dot_rename(S)
%   % renames 'dccfcrnirsdot_Sub02.mat' → 'processednirsdot_Sub02.mat'
%
% -------------------------------------------------------------------------

settings_only = false;
if ischar(S) && strcmp(S,'S')
    S               = [];
    settings_only   = true;
elseif ischar(S) && contains(S,'genscript')
    D               = genscript(S);
    return
end

try S.rename;    catch, S.rename    = [];    end
try S.overwrite; catch, S.overwrite = false; end

if settings_only
    D = gencode(S)';
    return
end

dot_banner('progress',mfilename)

D = dot_load(S);


save_path = D.save.path;
save_name = D.save.name;

% Identify type
if contains(save_name,'nirs')
    type_token = 'nirsdot';
elseif contains(save_name,'phys')
    type_token = 'physdot';
elseif contains(save_name,'merge')
    type_token = 'mergedot';
else
    type_token = 'dot';
end

% Extract suffix (everything after token)
parts = strsplit(save_name,type_token);
if numel(parts) < 2
    error('Could not parse save_name: %s',save_name)
end
suffix = parts{2};

% New name
new_name = [S.rename type_token suffix];

% Save with new name
D.save.name = new_name;
save(fullfile(save_path,new_name),'D')

dot_banner('complete',mfilename)

function D = genscript(mode)

% Parse S.rename from mode: expects "-rename::TOKEN"
rename_token = regexp(mode, '(?<=-rename::)\S+', 'match', 'once');
if isempty(rename_token)
    error('dot_rename requires -rename::newname specification')
end


D           = dot_pipeline_gen_init(mode);
D{end+1,1}  = sprintf('S.rename = ''%s'';', rename_token);
D{end+1,1}  = 'S.overwrite = false;';
D{end+1,1}  = '';
D{end+1,1}  = 'D = dot_rename(S);';