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
if isempty(station_name), error('STATION not set'); end
if isempty(chain_id), error('CHAIN_ID not set'); end
chain_num = str2double(chain_id);

tag = 'cyclic';
workdir = fullfile(base, 'Codes/Mod5_HBI/New_Real_Data_Inv/30k_uncorrelated_noise/results', ...
    [station_name '_' tag], sprintf('chain%02d', chain_num));
if ~exist(workdir, 'dir'), mkdir(workdir); end
cd(workdir);
fprintf('Working directory: %s\n', workdir);
fprintf('Station %s, Chain %d/10, Cyclic burn-in + probes, Zach steps\n', station_name, chain_num);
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

prior.step_size = [
    0.50; 0.50; 0.50;
    2.50; 2.50; 2.50;
    2.50; 2.50; 2.50;
    0.08; 0.08; 0.08;
    0.08; 0.08; 0.08;
    0.08; 0.08; 0.08; 0.08
];

fprintf('Zach-grouped step sizes: ');
fprintf('%.2f ', prior.step_size);
fprintf('\n');

prior.mcmc.n_iterations = 30000;
prior.mcmc.burn_in = 15000;
prior.mcmc.thin = 20;
prior.mcmc.tau_max = 5.0;
prior.mcmc.tau_cooldown = 15000;
prior.mcmc.n_chains = 1;
prior.mcmc.base_seed = 60000 + chain_num * 1000;
prior.noise.use_correlated = false;

fprintf('MCMC: %d iter, burn=%d (3 cycles of %d), thin=%d, tau_max=%.1f\n', ...
    prior.mcmc.n_iterations, prior.mcmc.burn_in, prior.mcmc.burn_in/3, prior.mcmc.thin, prior.mcmc.tau_max);
fprintf('Post burn-in: probes every 3000 iter, tau=2.5 for 300 iter\n');
fprintf('Expected samples: %d per chain\n', floor((prior.mcmc.n_iterations - prior.mcmc.burn_in) / prior.mcmc.thin));

t0 = tic;
[results, accept_info] = c8_run_multi_chain_cyclic(data, prior);
elapsed = toc(t0);

results.station = station;
results.data = data;
results.step_tag = tag;
results.elapsed_seconds = elapsed;
results.elapsed_str = sprintf('%.1f hr', elapsed/3600);
results.job_id = chain_num;

outfile = sprintf('hbi_uncorr_%s_%s_chain%02d.mat', station_name, tag, chain_num);
save(fullfile(workdir, outfile), 'results', 'accept_info', 'data', 'prior', '-v7.3');
fprintf('Results saved: %s\n', fullfile(workdir, outfile));
fprintf('Elapsed: %s\n', results.elapsed_str);
fprintf('Finished: %s\n', datestr(now));
