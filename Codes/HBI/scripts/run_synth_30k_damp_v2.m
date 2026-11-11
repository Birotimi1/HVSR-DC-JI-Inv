clear; clc; close all;
clear c3_compute_likelihood c3_compute_likelihood_damp c2_initialize_hbi_model forward_model forward_model_damp
% Synthetic inversion using production cyclic_damp engine
% Matches real-data engine exactly: cyclic burn-in, damped HVSR, DR_damp
% Env vars: CASE_NAME (ecm1_thin/moderate/thick), DATA_TYPES, CHAIN_ID
% BIR 2026-10-01

% Packaging update (2026-11-11): explicit code, data and solver paths.
addpath(fileparts(fileparts(mfilename('fullpath'))));
paths = setup_hbi_paths(true);

case_name  = getenv('CASE_NAME');
data_types = getenv('DATA_TYPES');
chain_id   = getenv('CHAIN_ID');
if isempty(case_name),  error('CASE_NAME not set'); end
if isempty(data_types), error('DATA_TYPES not set'); end
if isempty(chain_id),   error('CHAIN_ID not set'); end
chain_num = str2double(chain_id);
assert(isfinite(chain_num) && chain_num >= 1 && chain_num == fix(chain_num), ...
    'CHAIN_ID must be a positive integer.');

synth_base = paths.synth_dir;

datafile = fullfile(synth_base, 'data', sprintf('synth_%s.mat', case_name));
if ~exist(datafile, 'file'), error('Data file not found: %s', datafile); end
S = load(datafile, 'syn_data', 'true_model');
syn_data   = S.syn_data;
true_model = S.true_model;

tag = 'damp_v2';
test_tag = sprintf('%s_%s_%s', case_name, data_types, tag);
workdir = fullfile(paths.results_dir, test_tag, sprintf('chain%02d', chain_num));
if ~exist(workdir, 'dir'), mkdir(workdir); end
cd(workdir);
fprintf('Workdir: %s\n', workdir);
fprintf('Case: %s, Data: %s, Chain %d/10, cyclic_damp engine\n', case_name, data_types, chain_num);
fprintf('Damping: apsv=1e-3, ash=1e-3\n');
fprintf('Started: %s\n\n', datestr(now));

data = select_data_types(syn_data, data_types);

fprintf('Data points:\n');
if isfield(data,'hvsr'),  fprintf('  hvsr: %d pts\n', length(data.hvsr.f)); end
if isfield(data,'ellip'), fprintf('  ellip: %d pts\n', length(data.ellip.T)); end
if isfield(data,'cph'),   fprintf('  cph: %d pts\n', length(data.cph.T)); end
if isfield(data,'ugr'),   fprintf('  ugr: %d pts\n', length(data.ugr.T)); end

prior = c1_define_hbi_prior(data);

prior.step_size = [
    0.50; 0.50; 0.50;
    2.50; 2.50; 2.50;
    2.50; 2.50; 2.50;
    0.08; 0.08; 0.08;
    0.08; 0.08; 0.08;
    0.08; 0.08; 0.08; 0.08
];

prior.mcmc.n_iterations = 30000;
prior.mcmc.burn_in = 15000;
prior.mcmc.thin = 20;
prior.mcmc.tau_max = 5.0;
prior.mcmc.n_chains = 1;
prior.mcmc.base_seed = 80000 + chain_num * 1000;
prior.noise.use_correlated = false;

fprintf('Step sizes: '); fprintf('%.2f ', prior.step_size); fprintf('\n');
fprintf('MCMC: %d iter, burn=%d (3 cycles), thin=%d, tau_max=%.1f, seed=%d\n', ...
    prior.mcmc.n_iterations, prior.mcmc.burn_in, prior.mcmc.thin, prior.mcmc.tau_max, prior.mcmc.base_seed);

t0 = tic;
[results, accept_info] = c8_run_multi_chain_cyclic_damp(data, prior);
elapsed = toc(t0);

results.true_model = true_model;
results.syn_data = syn_data;
results.data_types = data_types;
results.step_tag = tag;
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
    case 'all',          use = [1 1 1 1];
    case 'hvsr_only',    use = [1 0 0 0];
    case 'ellip_only',   use = [0 1 0 0];
    case 'disp_only',    use = [0 0 1 1];
    case 'hvsr_ellip',   use = [1 1 0 0];
    case 'hvsr_disp',    use = [1 0 1 1];
    case 'ellip_disp',   use = [0 1 1 1];
    case 'no_hvsr',      use = [0 1 1 1];
    case 'no_ellip',     use = [1 0 1 1];
    case 'no_ugr',       use = [1 1 1 0];
    case 'no_cph',       use = [1 1 0 1];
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
