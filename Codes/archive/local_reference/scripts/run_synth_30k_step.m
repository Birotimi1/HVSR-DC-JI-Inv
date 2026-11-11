clear; clc; close all;
clear c3_compute_likelihood c2_initialize_hbi_model forward_model

base = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion';
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new'));
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new', 'Functions'));
addpath(fullfile(base, 'Codes', 'Mod1_forward_models'));
addpath(fullfile(base, 'AGU_models', 'functions'));
addpath(fullfile(base, 'Codes', 'functions'));
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

case_name  = getenv('CASE_NAME');
data_types = getenv('DATA_TYPES');
chain_id   = getenv('CHAIN_ID');
step_mult_str = getenv('STEP_MULT');
if isempty(case_name),  error('CASE_NAME not set'); end
if isempty(data_types), error('DATA_TYPES not set'); end
if isempty(chain_id),   error('CHAIN_ID not set'); end
if isempty(step_mult_str), error('STEP_MULT not set'); end
chain_num = str2double(chain_id);
step_mult = str2double(step_mult_str);

synth_base = fullfile(base, 'Codes', 'Mod5_HBI', 'New_Real_Data_Inv', ...
    'Uncorrelated_Noise', 'synthetics');

datafile = fullfile(synth_base, 'data', sprintf('synth_%s.mat', case_name));
if ~exist(datafile, 'file'), error('Data file not found: %s', datafile); end
S = load(datafile, 'syn_data', 'true_model');
syn_data   = S.syn_data;
true_model = S.true_model;

test_tag = sprintf('%s_%s_step%dx', case_name, data_types, step_mult);
workdir = fullfile(base, 'Codes/Mod5_HBI/New_Real_Data_Inv/30k_uncorrelated_noise/results', test_tag, sprintf('chain%02d', chain_num));
if ~exist(workdir, 'dir'), mkdir(workdir); end
cd(workdir);
fprintf('Workdir: %s\n', workdir);
fprintf('Case: %s, Data: %s, Chain %d/10, Step: %dx\n', case_name, data_types, chain_num, step_mult);
fprintf('Started: %s\n\n', datestr(now));

data = select_data_types(syn_data, data_types);

fprintf('Data points:\n');
if isfield(data,'hvsr'),  fprintf('  hvsr: %d pts\n', length(data.hvsr.f)); end
if isfield(data,'ellip'), fprintf('  ellip: %d pts\n', length(data.ellip.T)); end
if isfield(data,'cph'),   fprintf('  cph: %d pts\n', length(data.cph.T)); end
if isfield(data,'ugr'),   fprintf('  ugr: %d pts\n', length(data.ugr.T)); end

prior = c1_define_hbi_prior(data);

fprintf('Original step sizes: ');
fprintf('%.4f ', prior.step_size);
fprintf('\n');

prior.step_size = prior.step_size * step_mult;

fprintf('Scaled step sizes (%dx): ', step_mult);
fprintf('%.4f ', prior.step_size);
fprintf('\n');

prior.mcmc.n_iterations = 30000;
prior.mcmc.burn_in = 20000;
prior.mcmc.thin = 25;
prior.mcmc.tau_cooldown = 20000;
prior.mcmc.n_chains = 1;
prior.mcmc.base_seed = 70000 + chain_num * 1000;
prior.noise.use_correlated = false;

fprintf('MCMC: %d iter, burn=%d, thin=%d, seed=%d\n', ...
    prior.mcmc.n_iterations, prior.mcmc.burn_in, prior.mcmc.thin, prior.mcmc.base_seed);

t0 = tic;
[results, accept_info] = c8_run_multi_chain(data, prior);
elapsed = toc(t0);

results.true_model = true_model;
results.syn_data = syn_data;
results.data_types = data_types;
results.step_mult = step_mult;
results.step_tag = sprintf('step%dx', step_mult);
results.elapsed_seconds = elapsed;
results.elapsed_str = sprintf('%.1f hr', elapsed/3600);
results.chain_id = chain_num;

outfile = sprintf('synth_%s_chain%02d.mat', test_tag, chain_num);
save(fullfile(workdir, outfile), 'results', 'accept_info', 'data', 'prior', '-v7.3');
fprintf('Saved: %s\n', outfile);
fprintf('Elapsed: %.1f hr\n', elapsed/3600);
fprintf('Finished: %s\n', datestr(now));


function data = select_data_types(syn_data, tag)
data = struct();
switch lower(tag)
    case 'all',        use = [1 1 1 1];
    case 'hvsr_only',  use = [1 0 0 0];
    case 'ellip_only', use = [0 1 0 0];
    case 'disp_only',  use = [0 0 1 1];
    case 'hvsr_ellip', use = [1 1 0 0];
    case 'hvsr_disp',  use = [1 0 1 1];
    case 'ellip_disp', use = [0 1 1 1];
    otherwise, error('Unknown data_types: %s', tag);
end
if use(1) && isfield(syn_data,'hvsr')
    data.hvsr.f = syn_data.hvsr.f(:); data.hvsr.obs = syn_data.hvsr.obs(:); data.hvsr.sig = syn_data.hvsr.sig(:);
end
if use(2) && isfield(syn_data,'ellip')
    data.ellip.T = syn_data.ellip.T(:); data.ellip.obs = syn_data.ellip.obs(:); data.ellip.sig = syn_data.ellip.sig(:);
end
if use(3) && isfield(syn_data,'cph')
    data.cph.T = syn_data.cph.T(:); data.cph.obs = syn_data.cph.obs(:); data.cph.sig = syn_data.cph.sig(:);
end
if use(4) && isfield(syn_data,'ugr')
    data.ugr.T = syn_data.ugr.T(:); data.ugr.obs = syn_data.ugr.obs(:); data.ugr.sig = syn_data.ugr.sig(:);
end
end
