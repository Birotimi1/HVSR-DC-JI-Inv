function paths = setup_paths(require_native)
%SETUP_PATHS Activate production damped HBI, excluding historical engines.
% Historical configuration remains in Codes/archive/setup_paths_github_main.m.
% Packaging update: 2026-11-11; see Codes/HBI/README.md.
if nargin < 1, require_native = false; end
addpath(fullfile(fileparts(mfilename('fullpath')), 'HBI'));
paths = setup_hbi_paths(require_native);
end
