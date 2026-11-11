% Forward-generate five observables for the thin ECM1 v2 true model.
% Run this companion to generate_ecm1_synthetics_v2.m in MATLAB or Octave.
% Clean predictions by default; no MCMC or parameter recovery is performed.
script_dir = fileparts(mfilename('fullpath'));
base = script_dir;
for level = 1:5, base = fileparts(base); end
addpath(fullfile(base, 'AGU_models', 'five_observable_test'));

cfg = struct();
cfg.case_names = {'ecm1_thin'};
cfg.project_root = base;
cfg.shared_project = '/Volumes/AS-Filer/EES/jbrussel/SharedData/HVSR-Joint-Inversion';
cfg.output_root = getenv('HBI_SYNTH_FIVE_OUTPUT');
if isempty(cfg.output_root)
    cfg.output_root = fullfile(fileparts(script_dir), 'synthetics_five_observables');
end
cfg.make_plot = exist('OCTAVE_VERSION', 'builtin') == 0;
cfg.add_noise = false;                  % true: optional synthetic noise experiment
cfg.seed = 42;
cfg.max_layer_thickness_km = 2;         % subdivision preserves physical interfaces
cfg.rf = struct('rayp_s_km', 0.06, 'gaussian_alpha', 2.5, ...
    'dt', 0.025, 'npts', 4096, 'delay', 10, 'plot_window', [-2 25]);
% Optional noise: same four absolute sigmas as v2; RF=0.02 is illustrative.
cfg.noise_abs = struct('hvsr', 0.10, 'ellip', 0.05, 'cph', 0.03, 'ugr', 0.05, 'rf', 0.02);

manifest = generate_ecm1_five_observables(cfg);
fprintf('\nFive-observable synthetic run: %s\n', manifest.output_dir);
