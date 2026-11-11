clear; clc; close all;
clear c3_compute_likelihood c2_initialize_hbi_model forward_model

base = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion';
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new'));
addpath(fullfile(base, 'Codes', 'Mod1_forward_models'));
addpath(fullfile(base, 'AGU_models', 'functions'));
addpath(fullfile(base, 'Codes', 'functions'));
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

tmpdir = fullfile(tempdir, sprintf('hbi_E31_07_%d', feature('getpid')));
mkdir(tmpdir); cd(tmpdir);
fprintf('Working directory: %s\n', tmpdir);
fprintf('Station E31, Job 07/20\n');
fprintf('Started: %s\n\n', datestr(now));

prior = c1_define_hbi_prior();
prior.mcmc.n_iterations = 30000;
prior.mcmc.burn_in = 8000;
prior.mcmc.thin = 25;
prior.mcmc.n_chains = 1;
prior.mcmc.base_seed = 54321 + str2double('07') * 1000;

load(fullfile(base, 'DATA', 'sta_datapack.mat'), 'sta');
idx_sta = find(contains({sta.name}, 'E31', 'IgnoreCase', true));
if isempty(idx_sta), error('Station E31 not found'); end
station = sta(idx_sta(1));
fprintf('Station: %s (lat=%.4f, lon=%.4f)\n', station.name, station.lat, station.lon);

data = struct();
if isfield(station.hvsr, 'f') && ~isempty(station.hvsr.f)
    data.hvsr.f = station.hvsr.f(:); data.hvsr.obs = station.hvsr.obs(:); data.hvsr.sig = station.hvsr.sig(:);
    fprintf('HVSR: %d pts\n', length(data.hvsr.f));
end
if isfield(station.ellip, 'T') && ~isempty(station.ellip.T)
    data.ellip.T = station.ellip.T(:); data.ellip.obs = station.ellip.obs(:); data.ellip.sig = station.ellip.sig(:);
    fprintf('Ellip: %d pts\n', length(data.ellip.T));
end
if isfield(station.cph, 'T') && ~isempty(station.cph.T)
    data.cph.T = station.cph.T(:); data.cph.obs = station.cph.obs(:); data.cph.sig = station.cph.sig(:);
    fprintf('Cph: %d pts\n', length(data.cph.T));
end
if isfield(station.ugr, 'T') && ~isempty(station.ugr.T)
    data.ugr.T = station.ugr.T(:); data.ugr.obs = station.ugr.obs(:); data.ugr.sig = station.ugr.sig(:);
    fprintf('Ugr: %d pts\n', length(data.ugr.T));
end

fprintf('MCMC: %d iter, burn=%d, thin=%d, chains=%d, seed=%d\n', ...
    prior.mcmc.n_iterations, prior.mcmc.burn_in, prior.mcmc.thin, prior.mcmc.n_chains, prior.mcmc.base_seed);

t0 = tic;
results = c8_run_multi_chain(data, prior);
elapsed = toc(t0);

results.station = station;
results.data = data;
results.elapsed_seconds = elapsed;
results.elapsed_str = sprintf('%.1f hr', elapsed/3600);
results.job_id = 07;

outdir = fullfile(base, 'Codes', 'Mod5_HBI', 'real_data_inversion', 'results_multi');
outfile = sprintf('hbi_results_%s_job%s.mat', strrep(station.name, '.', '_'), '07');
save(fullfile(outdir, outfile), 'results', 'data', 'prior', '-v7.3');
fprintf('Results saved: %s\n', outfile);
fprintf('Elapsed: %s\n', results.elapsed_str);
fprintf('Finished: %s\n', datestr(now));
