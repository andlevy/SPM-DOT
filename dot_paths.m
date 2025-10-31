function [DDir,SDirs,GDir] = dot_paths(S)


if ~isstruct(S) && strcmp(S,'dir')
    DDir = fileparts(which('dot_paths'));
    return
end

try S.addpaths;         catch, S.addpaths        = true;  end
try S.datapaths;        catch, S.datapaths       = false; end
try S.data_dir;         catch, S.data_dir        = '';    end


if S.addpaths

    dotdir = fileparts(which('dot_paths'));
    dot_setup_spm();
    addpath(fullfile(dotdir,'external','spm-main'))
    addpath(fullfile(dotdir,'external','spm-main','matlabbatch'))
    addpath(genpath(fullfile(dotdir,'external','matlab_toolboxes')))
    addpath(fullfile(dotdir,'external','homer2'))
    addpath(genpath(fullfile(dotdir,'external','spm_fnirs')))
    addpath(genpath(fullfile(dotdir,'external','nfri_functions')))
    addpath(genpath(fullfile(dotdir,'external','tapas-master','PhysIO','code')))
    spm('defaults','eeg')

end

if S.datapaths

    DDir  = S.data_dir;                 % Data Directory
    SDirs = cellstr(spm_select('FPList',DDir,'dir','^Subject'));
    GDir  = fullfile(DDir,'Group');
    if ~exist("GDir")
        fprintf(['Making group directory: ' GDir])
        mkdir(GDir)
    end

else

    DDir = [];
    SDirs= [];
    GDir = [];
end

