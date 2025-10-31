function list = dot_function_list(prefix)

dotdir          = fileparts(which(mfilename));
files_m         = dir(fullfile(dotdir, [prefix '*.m']));
files_mlapp     = dir(fullfile(dotdir, [prefix '*.mlapp']));
files           = [files_m; files_mlapp];
function_names  = string({files.name});
list            = erase(function_names,'.mlapp');
list            = erase(list, '.m');  % Remove the '.m' extension
