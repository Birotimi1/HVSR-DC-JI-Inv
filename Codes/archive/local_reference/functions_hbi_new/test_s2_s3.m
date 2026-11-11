clear; clc; close all;
fprintf('Testing S2 + S3 pipeline\n\n');

[syn_data, true_model] = s1_generate_synthetic_data('thin_sed', 'independent');

mcmc_opts.n_iterations = 500;
mcmc_opts.burn_in = 100;
mcmc_opts.thin = 5;
mcmc_opts.n_chains = 2;
results = s2_run_synthetic_inversion(syn_data, true_model, mcmc_opts);

report = s3_evaluate_recovery(results);

fprintf('\nPipeline test passed.\n');
