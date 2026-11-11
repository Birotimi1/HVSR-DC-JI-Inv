clear; clc; close all;

base = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion';
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new'));
addpath(fullfile(base, 'Codes', 'Mod1_forward_models'));
addpath(fullfile(base, 'AGU_models', 'functions'));
addpath(fullfile(base, 'Codes', 'functions'));
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

tmpdir = fullfile(tempdir, sprintf('hbi_mod_%d', feature('getpid')));
mkdir(tmpdir);
cd(tmpdir);
fprintf('Working directory: %s\n', tmpdir);

fprintf('Production: moderate_sed, independent noise\n');
fprintf('Started: %s\n\n', datestr(now));

[syn_data, true_model] = s1_generate_synthetic_data('moderate_sed', 'independent');

mcmc_opts.n_iterations = 15000;
mcmc_opts.burn_in = 5000;
mcmc_opts.thin = 25;
mcmc_opts.n_chains = 3;

results = s2_run_synthetic_inversion(syn_data, true_model, mcmc_opts);
report = s3_evaluate_recovery(results);

outdir = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/Mod5_HBI/functions_hbi_new';
copyfile('s2_results_moderate_sed_independent.mat', outdir);
copyfile('s3_recovery_moderate_sed_independent.png', outdir);
copyfile('s1_synthetic_data_moderate_sed_independent.png', outdir);

fprintf('\nFinished: %s\n', datestr(now));
