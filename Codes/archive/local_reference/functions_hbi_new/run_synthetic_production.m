clear; clc; close all;

fprintf('Production Synthetic Test: thin_sed, independent noise\n');
fprintf('Started: %s\n\n', datestr(now));

[syn_data, true_model] = s1_generate_synthetic_data('thin_sed', 'independent');

mcmc_opts.n_iterations = 10000;
mcmc_opts.burn_in = 2000;
mcmc_opts.thin = 20;
mcmc_opts.n_chains = 2;

results = s2_run_synthetic_inversion(syn_data, true_model, mcmc_opts);

report = s3_evaluate_recovery(results);

fprintf('\nFinished: %s\n', datestr(now));
