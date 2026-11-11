clear; clc; close all;
clear c3_compute_likelihood c2_initialize_hbi_model forward_model

base = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion';
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new'));
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new', 'Functions'));
addpath(fullfile(base, 'Codes', 'Mod1_forward_models'));
addpath(fullfile(base, 'AGU_models', 'functions'));
addpath(fullfile(base, 'Codes', 'functions'));
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

station_name = getenv('STATION');
chain_id = getenv('CHAIN_ID');
step_mult_str = getenv('STEP_MULT');
if isempty(station_name), error('STATION not set'); end
if isempty(chain_id), error('CHAIN_ID not set'); end
if isempty(step_mult_str), error('STEP_MULT not set'); end
chain_num = str2double(chain_id);
step_mult = str2double(step_mult_str);

tag = sprintf('step%dx', step_mult);

workdir = fullfile(base, 'Codes/Mod5_HBI/New_Real_Data_Inv/30k_uncorrelated_noise/results', ...
    [station_name '_' tag], sprintf('chain%02d', chain_num));
if ~exist(workdir, 'dir'), mkdir(workdir); end
cd(workdir);
fprintf('Working directory: %s\n', workdir);
fprintf('Station %s, Chain %d/10, Step multiplier: %dx\n', station_name, chain_num, step_mult);
fprintf('Started: %s\n\n', datestr(now));

load(fullfile(base, 'DATA', 'sta_datapack.mat'), 'sta');
idx_sta = find(contains({sta.name}, station_name, 'IgnoreCase', true));
if isempty(idx_sta), error('Station %s not found in datapack', station_name); end
station = sta(idx_sta(1));
fprintf('Station: %s (lat=%.4f, lon=%.4f)\n', station.name, station.lat, station.lon);

data = struct();
if isfield(station.hvsr, 'f') && ~isempty(station.hvsr.f)
    data.hvsr.f = station.hvsr.f(:); data.hvsr.obs = station.hvsr.obs(:); data.hvsr.sig = station.hvsr.sig(:);
end
if isfield(station.ellip, 'T') && ~isempty(station.ellip.T)
    data.ellip.T = station.ellip.T(:); data.ellip.obs = station.ellip.obs(:); data.ellip.sig = station.ellip.sig(:);
end
if isfield(station.cph, 'T') && ~isempty(station.cph.T)
    data.cph.T = station.cph.T(:); data.cph.obs = station.cph.obs(:); data.cph.sig = station.cph.sig(:);
end
if isfield(station.ugr, 'T') && ~isempty(station.ugr.T)
    data.ugr.T = station.ugr.T(:); data.ugr.obs = station.ugr.obs(:); data.ugr.sig = station.ugr.sig(:);
end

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

fprintf('MCMC: %d iter, burn=%d, thin=%d, chain=%d, seed=%d\n', ...
    prior.mcmc.n_iterations, prior.mcmc.burn_in, prior.mcmc.thin, prior.mcmc.n_chains, prior.mcmc.base_seed);

t0 = tic;
[results, accept_info] = c8_run_multi_chain(data, prior);
elapsed = toc(t0);

results.station = station;
results.data = data;
results.step_mult = step_mult;
results.step_tag = tag;
results.elapsed_seconds = elapsed;
results.elapsed_str = sprintf('%.1f hr', elapsed/3600);
results.job_id = chain_num;

outfile = sprintf('hbi_uncorr_%s_%s_chain%02d.mat', station_name, tag, chain_num);
save(fullfile(workdir, outfile), 'results', 'accept_info', 'data', 'prior', '-v7.3');
fprintf('Results saved: %s\n', fullfile(workdir, outfile));
fprintf('Elapsed: %s\n', results.elapsed_str);
fprintf('Finished: %s\n', datestr(now));
