clear; clc; close all;

base = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion';
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new'));
addpath(fullfile(base, 'Codes', 'Mod1_forward_models'));
addpath(fullfile(base, 'AGU_models', 'functions'));
addpath(fullfile(base, 'Codes', 'functions'));
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

tmpdir = fullfile(tempdir, sprintf('hbi_corr_%d', feature('getpid')));
mkdir(tmpdir);
cd(tmpdir);
fprintf('Working directory: %s\n', tmpdir);

fprintf('Correlated noise test: moderate_sed\n');
fprintf('Started: %s\n\n', datestr(now));

[syn_data, true_model] = s1_generate_synthetic_data('moderate_sed', 'correlated');

mcmc_opts.n_iterations = 15000;
mcmc_opts.burn_in = 5000;
mcmc_opts.thin = 25;
mcmc_opts.n_chains = 3;
mcmc_opts.data_types = 'all';

results = s2_run_synthetic_inversion(syn_data, true_model, mcmc_opts);
report = s3_evaluate_recovery(results);

outdir = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/Mod5_HBI/functions_hbi_new';
copyfile('s2_results_moderate_sed_correlated_all.mat', outdir);

fprintf('\nFinished: %s\n', datestr(now));
