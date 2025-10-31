function [spmDir, verStr] = dot_setup_spm(varargin)
%SETUP_SPM Install stable SPM into ./external/spm if absent.
% Usage:
%   [spmDir, verStr] = setup_spm()
%   [spmDir, verStr] = setup_spm('BaseDir', pwd, 'Force', false)
%
% Inputs:
%   BaseDir  Project root that contains the 'external' folder. Default: pwd
%   Force    If true, re-install even if external/spm exists. Default: false
%
% Outputs:
%   spmDir   Full path to external/spm
%   verStr   spm('Ver') if callable, else empty

% Parameters
p = inputParser;
addParameter(p, 'Force', false, @(x)islogical(x) || isnumeric(x));
parse(p, varargin{:});

force   = logical(p.Results.Force);
baseDir = fileparts(which('dot_paths'));
extDir  = fullfile(baseDir, 'external');
spmDir  = fullfile(extDir, 'spm-main');
verStr  = '';

% If SPM already present and not forcing, just add path and exit
if exist(spmDir, 'dir') && ~force
    addpath(spmDir);
    try, verStr = spm('Ver'); end %#ok<TRYNC>
    fprintf('SPM already present at %s\n', spmDir);
    return;
end

% Determine latest stable release zip URL via GitHub API
zipURL = '';
try
    opts = weboptions('Timeout', 30, 'HeaderFields', {'User-Agent','MATLAB'});
    rel  = webread('https://api.github.com/repos/spm/spm/releases/latest', opts);
    % Prefer an attached asset that looks like a zip, else build from tag
    if isfield(rel, 'assets') && ~isempty(rel.assets)
        for k = 1:numel(rel.assets)
            if endsWith(rel.assets(k).browser_download_url, '.zip')
                zipURL = rel.assets(k).browser_download_url;
                break;
            end
        end
    end
    if isempty(zipURL) && isfield(rel, 'tag_name')
        % Fallback: construct a zip from the tag if no asset provided
        tag = rel.tag_name;
        % Common patterns: rNNNN, 25.01.02 etc
        zipURL = sprintf('https://github.com/spm/spm/archive/refs/tags/%s.zip', tag);
    end
catch
    % Hard fallback to a known stable snapshot if API fails
    % Update this constant when you next revise the script
    zipURL = 'https://github.com/spm/spm/releases/download/25.01.02/spm_25.01.02.zip';
end

% Download to temp
tmpZip = fullfile(tempdir, 'spm_stable.zip');
fprintf('Downloading stable SPM from:\n  %s\n', zipURL);
websave(tmpZip, zipURL);

% Clean any prior partial install if forcing
if exist(spmDir, 'dir')
    fprintf('Removing existing %s\n', spmDir);
    rmdir(spmDir, 's');
end

% Unzip into external, then normalise to external/spm
fprintf('Unzipping into %s\n', extDir);
% Unzip and capture the list of extracted files
unzip(tmpZip, extDir);
movefile(fullfile(extDir,'spm'),spmDir)


% Sanity check: spm.m should now be at spmDir/spm.m
if ~isfile(fullfile(spmDir, 'spm.m'))
    error('SPM root not found at %s (missing spm.m).', spmDir);
end
% Add to path recursively and save
addpath(spmDir);

% Verify
try
    verStr = spm('Ver');
    fprintf('SPM installed at %s\nDetected version: %s\n', spmDir, verStr);
catch ME
    warning('SPM installed at %s but could not run spm(''Ver''): %s', spmDir, ME.message);
end
end
