function paths = setup_hbi_paths(require_native, overrides)
%SETUP_HBI_PATHS Select only the production damped HBI code and its library.
% Paths are absolute. Frequencies are Hz, periods s, thicknesses km, Vs km/s.
% Set HBI_DATA_FILE, HBI_SYNTH_DIR, HBI_RESULTS_DIR, HBI_CPS_BIN and
% HBI_HVF_BIN before calling a run script. Empty solver settings use PATH.
% This function configures paths; it does not run a forward model/inversion.
% Packaging update: 2026-11-11. Numerical model settings are unchanged.

if nargin < 1, require_native = false; end
if nargin < 2, overrides = struct(); end
hbi = fileparts(mfilename('fullpath'));
repo = fileparts(fileparts(hbi));
paths.base = repo;
paths.functions = fullfile(hbi, 'Functions');
paths.data_file = setting('HBI_DATA_FILE', fullfile(repo, 'DATA', 'sta_datapack.mat'));
paths.synth_dir = setting('HBI_SYNTH_DIR', fullfile(repo, 'DATA', 'synthetics'));
paths.results_dir = setting('HBI_RESULTS_DIR', fullfile(repo, 'results', 'HBI'));
paths.cps_bin = getenv('HBI_CPS_BIN');
paths.hv_dfa_bin = getenv('HBI_HVF_BIN');
names = fieldnames(overrides);
for k = 1:numel(names), paths.(names{k}) = overrides.(names{k}); end
% MATLAB code always comes from this checkout, even with external data paths.
paths.base = repo;
paths.functions = fullfile(hbi, 'Functions');

% Remove this repository's historical paths if genpath was used earlier.
entries = strsplit(path, pathsep);
codes = fullfile(repo, 'Codes');
for k = 1:numel(entries)
    if startsWith(entries{k}, [codes filesep]), rmpath(entries{k}); end
end
folders = {hbi, paths.functions, fullfile(hbi,'forward'), fullfile(hbi,'scripts')};
for k = 1:numel(folders), addpath(folders{k}, '-begin'); end

% Prepend solver directories without discarding the caller's system PATH.
native_dirs = {paths.cps_bin, paths.hv_dfa_bin};
entries = strsplit(getenv('PATH'), pathsep);
for k = numel(native_dirs):-1:1
    d = native_dirs{k};
    if isempty(d), continue; end
    if ~isfolder(d), error('HBI:MissingSolverDirectory', 'Missing solver directory: %s', d); end
    entries(strcmp(entries,d)) = [];
    entries = [{d}, entries];
end
setenv('PATH', strjoin(entries, pathsep));
% Keep explicit prior/worker overrides authoritative over unrelated PATH entries.
setenv('HBI_HVF_BIN', paths.hv_dfa_bin);

% The current directory takes precedence over addpath: reject shadowed code.
for k = 1:numel(folders)
    files = dir(fullfile(folders{k}, '*.m'));
    for j = 1:numel(files)
        [~, name] = fileparts(files(j).name);
        expected = fullfile(folders{k}, files(j).name);
        actual = which(name);
        if ~strcmp(actual, expected)
            error('HBI:ShadowedCode', '%s resolves to %s; expected %s. Change folder and rerun setup.', name, actual, expected);
        end
    end
end

if require_native
    % surf96 also invokes other CPS executables; retain the complete CPS bin.
    [exe, digest] = hbi_hvf_executable(true);
    fprintf('[setup] HVf_real64: %s (SHA-256 %s)\n', exe, digest);
    [status, location] = system('command -v surf96');
    if status ~= 0 || isempty(strtrim(location))
        error('HBI:MissingExecutable', 'Cannot find surf96. Set HBI_CPS_BIN or PATH.');
    end
    fprintf('[setup] surf96: %s\n', strtrim(location));
end
end

function value = setting(name, fallback)
value = getenv(name);
if isempty(value), value = fallback; end
end
