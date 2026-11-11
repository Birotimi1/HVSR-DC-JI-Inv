clear; clc; close all;
clear c3_compute_likelihood c2_initialize_hbi_model forward_model

base = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion';
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new'));
addpath(fullfile(base, 'Codes', 'Mod1_forward_models'));
addpath(fullfile(base, 'AGU_models', 'functions'));
addpath(fullfile(base, 'Codes', 'functions'));
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

tmpdir = fullfile(tempdir, sprintf('hbi_W21_%d', feature('getpid')));
mkdir(tmpdir); cd(tmpdir);
fprintf('Working directory: %s\n', tmpdir);
fprintf('Real Data Inversion: Station W21\n');
fprintf('Started: %s\n\n', datestr(now));

prior = c1_define_hbi_prior();

load(fullfile(base, 'DATA', 'sta_datapack.mat'), 'sta');
idx_sta = find(contains({sta.name}, 'W21', 'IgnoreCase', true));
if isempty(idx_sta), error('Station W21 not found'); end
station = sta(idx_sta(1));
fprintf('Station: %s (lat=%.4f, lon=%.4f)\n', station.name, station.lat, station.lon);

data = struct();
if isfield(station.hvsr, 'f') && ~isempty(station.hvsr.f)
    data.hvsr.f   = station.hvsr.f(:);
    data.hvsr.obs = station.hvsr.obs(:);
    data.hvsr.sig = station.hvsr.sig(:);
    fprintf('HVSR: %d points, f=[%.2f, %.2f] Hz\n', length(data.hvsr.f), min(data.hvsr.f), max(data.hvsr.f));
end
if isfield(station.ellip, 'T') && ~isempty(station.ellip.T)
    data.ellip.T   = station.ellip.T(:);
    data.ellip.obs = station.ellip.obs(:);
    data.ellip.sig = station.ellip.sig(:);
    fprintf('Ellip: %d points, T=[%.2f, %.2f] s\n', length(data.ellip.T), min(data.ellip.T), max(data.ellip.T));
end
if isfield(station.cph, 'T') && ~isempty(station.cph.T)
    data.cph.T   = station.cph.T(:);
    data.cph.obs = station.cph.obs(:);
    data.cph.sig = station.cph.sig(:);
    fprintf('Cph: %d points, T=[%.2f, %.2f] s\n', length(data.cph.T), min(data.cph.T), max(data.cph.T));
end
if isfield(station.ugr, 'T') && ~isempty(station.ugr.T)
    data.ugr.T   = station.ugr.T(:);
    data.ugr.obs = station.ugr.obs(:);
    data.ugr.sig = station.ugr.sig(:);
    fprintf('Ugr: %d points, T=[%.2f, %.2f] s\n', length(data.ugr.T), min(data.ugr.T), max(data.ugr.T));
end

prior.mcmc.n_iterations = 15000;
prior.mcmc.burn_in = 5000;
prior.mcmc.thin = 25;
prior.mcmc.n_chains = 3;

fprintf('\nMCMC: %d iterations, burn_in=%d, thin=%d, chains=%d\n', ...
    prior.mcmc.n_iterations, prior.mcmc.burn_in, prior.mcmc.thin, prior.mcmc.n_chains);

t0 = tic;
results = c8_run_multi_chain(data, prior);
elapsed = toc(t0);

results.station = station;
results.data = data;
results.elapsed_seconds = elapsed;
results.elapsed_str = sprintf('%.1f hr', elapsed/3600);

outdir = fullfile(base, 'Codes', 'Mod5_HBI', 'real_data_inversion', 'results');
outfile = sprintf('hbi_results_%s.mat', strrep(station.name, '.', '_'));
save(fullfile(outdir, outfile), 'results', 'data', 'prior', '-v7.3');
fprintf('\nResults saved: %s/%s\n', outdir, outfile);
fprintf('Elapsed: %s\n', results.elapsed_str);
fprintf('Finished: %s\n', datestr(now));
