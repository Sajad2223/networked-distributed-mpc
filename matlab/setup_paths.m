function setup_paths()
%SETUP_PATHS Add all project folders to the MATLAB path (idempotent).
here = fileparts(mfilename('fullpath'));   % .../matlab
root = fileparts(here);
addpath(here);                              % packages +sets, +net, ... resolve from here
addpath(fullfile(here, 'offline'));
addpath(fullfile(here, 'experiments'));
addpath(fullfile(here, 'tests'));
addpath(fullfile(root, 'config'));
if ~exist(fullfile(root, 'results'), 'dir')
    mkdir(fullfile(root, 'results'));
end
end
