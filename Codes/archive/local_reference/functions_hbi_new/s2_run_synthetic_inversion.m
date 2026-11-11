function results = s2_run_synthetic_inversion(syn_data, true_model, mcmc_opts)

if nargin < 3, mcmc_opts = struct(); end

fprintf('S2: Synthetic Inversion\n\n');

prior = true_model.prior;
prior = apply_mcmc_options(prior, mcmc_opts);
setup_paths(prior);

data = package_data(syn_data, mcmc_opts);

fprintf('Data included:\n');
if isfield(data, 'hvsr'),  fprintf('  HVSR:  %d points\n', length(data.hvsr.f)); end
if isfield(data, 'ellip'), fprintf('  Ellip: %d points\n', length(data.ellip.T)); end
if isfield(data, 'cph'),   fprintf('  Cph:   %d points\n', length(data.cph.T)); end
if isfield(data, 'ugr'),   fprintf('  Ugr:   %d points\n', length(data.ugr.T)); end

fprintf('\nMCMC settings:\n');
fprintf('  Iterations: %d\n', prior.mcmc.n_iterations);
fprintf('  Burn-in:    %d\n', prior.mcmc.burn_in);
fprintf('  Thin:       %d\n', prior.mcmc.thin);
fprintf('  Chains:     %d\n', prior.mcmc.n_chains);

fprintf('\nRunning multi-chain MCMC...\n');
t0 = tic;
results = c8_run_multi_chain(data, prior);
elapsed = toc(t0);

results.true_model = true_model;
results.syn_data = syn_data;
results.elapsed_seconds = elapsed;
results.elapsed_str = format_time(elapsed);
if isfield(mcmc_opts, 'data_types')
    results.data_types = mcmc_opts.data_types;
else
    results.data_types = 'all';
end

fprintf('\nS2 complete. Elapsed: %s\n', results.elapsed_str);
fprintf('Total samples: %d (%d chains x %d per chain)\n', ...
    results.n_total, results.n_chains, results.n_samples_per_chain);

n_converged = sum(results.Rhat < 1.1);
fprintf('Convergence: %d/%d parameters with Rhat < 1.1\n', n_converged, prior.n_params);

if isfield(mcmc_opts, 'data_types')
    tag = mcmc_opts.data_types;
else
    tag = 'all';
end
filename = sprintf('s2_results_%s_%s_%s.mat', true_model.case_name, true_model.noise_type, tag);
save(filename, 'results', '-v7.3');
fprintf('Results saved: %s\n', filename);

end


function prior = apply_mcmc_options(prior, opts)

if isfield(opts, 'n_iterations'), prior.mcmc.n_iterations = opts.n_iterations; end
if isfield(opts, 'burn_in'),      prior.mcmc.burn_in = opts.burn_in; end
if isfield(opts, 'thin'),         prior.mcmc.thin = opts.thin; end
if isfield(opts, 'n_chains'),     prior.mcmc.n_chains = opts.n_chains; end
if isfield(opts, 'base_seed'),    prior.mcmc.base_seed = opts.base_seed; end

end


function setup_paths(prior)

bin_path = prior.paths.cps_bin;
setenv('PATH', [bin_path, ':/usr/bin:/bin:/usr/sbin:/sbin']);

fwd_path   = fullfile(prior.paths.base, 'Codes', 'Mod1_forward_models');
func_path  = fullfile(prior.paths.base, 'AGU_models', 'functions');
codes_func = fullfile(prior.paths.base, 'Codes', 'functions');
hbi_path   = fullfile(prior.paths.base, 'Codes', 'Mod5_HBI', 'functions_hbi_new');

if ~contains(path, fwd_path),   addpath(fwd_path); end
if ~contains(path, func_path),  addpath(func_path); end
if ~contains(path, codes_func), addpath(codes_func); end
if ~contains(path, hbi_path),   addpath(hbi_path); end

end


function data = package_data(syn_data, mcmc_opts)

if isfield(mcmc_opts, 'data_types')
    tag = mcmc_opts.data_types;
else
    tag = 'all';
end

use_hvsr  = false;
use_ellip = false;
use_cph   = false;
use_ugr   = false;

switch lower(tag)
    case 'hvsr_only'
        use_hvsr = true;
    case 'hvsr_ellip'
        use_hvsr = true; use_ellip = true;
    case 'ellip_disp'
        use_ellip = true; use_cph = true; use_ugr = true;
    case 'hvsr_disp'
        use_hvsr = true; use_cph = true; use_ugr = true;
    case 'disp_only'
        use_cph = true; use_ugr = true;
    case 'all'
        use_hvsr = true; use_ellip = true; use_cph = true; use_ugr = true;
    otherwise
        use_hvsr = true; use_ellip = true; use_cph = true; use_ugr = true;
end

data = struct();

if use_hvsr && isfield(syn_data, 'hvsr')
    data.hvsr.f   = syn_data.hvsr.f(:);
    data.hvsr.obs = syn_data.hvsr.obs(:);
    data.hvsr.sig = syn_data.hvsr.sig(:);
end

if use_ellip && isfield(syn_data, 'ellip')
    data.ellip.T   = syn_data.ellip.T(:);
    data.ellip.obs = syn_data.ellip.obs(:);
    data.ellip.sig = syn_data.ellip.sig(:);
end

if use_cph && isfield(syn_data, 'cph')
    data.cph.T   = syn_data.cph.T(:);
    data.cph.obs = syn_data.cph.obs(:);
    data.cph.sig = syn_data.cph.sig(:);
end

if use_ugr && isfield(syn_data, 'ugr')
    data.ugr.T   = syn_data.ugr.T(:);
    data.ugr.obs = syn_data.ugr.obs(:);
    data.ugr.sig = syn_data.ugr.sig(:);
end

end


function s = format_time(t)

if t < 60
    s = sprintf('%.1f sec', t);
elseif t < 3600
    s = sprintf('%.1f min', t/60);
else
    s = sprintf('%.1f hr', t/3600);
end

end
