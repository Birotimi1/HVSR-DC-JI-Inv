clear; clc; close all;

fprintf('Step 1: Generate synthetic data\n');
[syn_data, true_model] = s1_generate_synthetic_data('thin_sed', 'independent');

fprintf('\nStep 2: Quick likelihood test\n');
prior = true_model.prior;
prior.paths.base = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion';
prior.paths.cps_bin = '/expanse/lustre/projects/syu127/brotimi/Inversion/bin';
prior.paths.hv_dfa_bin = '/expanse/lustre/projects/syu127/brotimi/Inversion/bin';

data.hvsr.f = syn_data.hvsr.f;
data.hvsr.obs = syn_data.hvsr.obs;
data.hvsr.sig = syn_data.hvsr.sig;
data.ellip.T = syn_data.ellip.T;
data.ellip.obs = syn_data.ellip.obs;
data.ellip.sig = syn_data.ellip.sig;
data.cph.T = syn_data.cph.T;
data.cph.obs = syn_data.cph.obs;
data.cph.sig = syn_data.cph.sig;
data.ugr.T = syn_data.ugr.T;
data.ugr.obs = syn_data.ugr.obs;
data.ugr.sig = syn_data.ugr.sig;

model = c2_initialize_hbi_model(prior);
sigma_e = model.sigma_e;
theta = model.theta;

fprintf('\nComputing 10 likelihoods...\n');
for i = 1:10
    [logL, ~, pred] = c3_compute_likelihood(theta, sigma_e, data, prior);
    fprintf('  iter %d: logL=%.2f\n', i, logL);
end

fprintf('\nStep 3: Run 50-iteration single chain\n');
prior.mcmc.n_iterations = 50;
prior.mcmc.burn_in = 10;
prior.mcmc.thin = 5;
results = c7_run_mcmc(data, prior);
fprintf('Samples saved: %d\n', results.n_samples);

fprintf('\nMinimal test passed.\n');
