clear; clc; close all;
clear c3_compute_likelihood c2_initialize_hbi_model forward_model

base = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion';
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new'));
addpath(fullfile(base, 'Codes', 'Mod1_forward_models'));
addpath(fullfile(base, 'AGU_models', 'functions'));
addpath(fullfile(base, 'Codes', 'functions'));
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

tmpdir = fullfile(tempdir, sprintf('hbi_test_%d', feature('getpid')));
mkdir(tmpdir); cd(tmpdir);

prior = c1_define_hbi_prior();
prior.mcmc.n_iterations = 500;
prior.mcmc.burn_in = 100;
prior.mcmc.thin = 5;
prior.mcmc.n_chains = 2;

load(fullfile(base, 'DATA', 'sta_datapack.mat'), 'sta');
idx_sta = find(contains({sta.name}, 'W05', 'IgnoreCase', true));
station = sta(idx_sta(1));

data = struct();
data.hvsr.f = station.hvsr.f(:); data.hvsr.obs = station.hvsr.obs(:); data.hvsr.sig = station.hvsr.sig(:);
data.ellip.T = station.ellip.T(:); data.ellip.obs = station.ellip.obs(:); data.ellip.sig = station.ellip.sig(:);
data.cph.T = station.cph.T(:); data.cph.obs = station.cph.obs(:); data.cph.sig = station.cph.sig(:);
data.ugr.T = station.ugr.T(:); data.ugr.obs = station.ugr.obs(:); data.ugr.sig = station.ugr.sig(:);

fprintf('Testing Metropolis sigma on W05 (500 iterations, 2 chains)\n\n');
results = c8_run_multi_chain(data, prior);
fprintf('\nTest complete.\n');
