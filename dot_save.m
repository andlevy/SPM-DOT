function D = dot_save(D,S,prefix)

% dot_save - Saves data structure to disk using settings
%
% FORMAT: dot_save(D, S, prefix)
%
% Inputs:
%   D               - Data structure to be saved
%   S               - Settings structure with optional fields:
%       .save.path   - Directory path to save file (overrides D.save.path)
%       .save.name   - File name to use when saving (overrides D.save.name)
%       .save.prefix - Optional prefix to prepend to file name
%   prefix          - (Optional) Alternative prefix to prepend to file name
%
% Output:
%   D               - Returns the updated structure with updated .save fields
%
% Function logic:
%   - Determines the save path and file name using S and/or D
%   - Applies prefix from S or input argument, if provided
%   - Ensures save directory exists
%   - Saves the data structure as a .mat file
%
% Notes:
%   - Prefix priority: S.save.prefix > input prefix
%   - Updates D.save.path and D.save.name before saving
%   - Creates the target folder if it doesn’t exist

try S.save.path;    catch, S.save.path   = []; end
try S.save.name;    catch, S.save.name   = []; end
try S.save.prefix;  catch, S.save.prefix = []; end

if ~isempty(S.save.path)
    save_path = S.save.path;
else
    save_path = D.save.path;
end

if ~isempty(S.save.name)
    save_name = S.save.name;
else
    save_name = D.save.name;
end

if ~isempty(S.save.prefix)
    save_name =  [S.save.prefix save_name];
elseif nargin > 2 && ~isempty(prefix)
    save_name = [prefix save_name];
end

D.save.name = save_name;
D.save.path = save_path;

if ~exist(save_path,'dir')
    mkdir(save_path)
end

save(fullfile(save_path,save_name),'D')