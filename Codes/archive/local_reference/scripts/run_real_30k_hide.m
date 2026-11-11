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
hide_obs = getenv('HIDE_OBS');
if isempty(station_name), error('STATION not set'); end
if isempty(chain_id), error('CHAIN_ID not set'); end
if isempty(hide_obs), error('HIDE_OBS not set'); end
chain_num = str2double(chain_id);

switch lower(hide_obs)
    case 'hvsr',  tag = 'noHVSR';
    case 'ugr',   tag = 'noUGR';
    case 'ellip', tag = 'noELLIP';
    otherwise, error('HIDE_OBS must be hvsr, ugr, or ellip');
end

workdir = fullfile(base, 'Codes/Mod5_HBI/New_Real_Data_Inv/30k_uncorrelated_noise/results', ...
    [station_name '_' tag], sprintf('chain%02d', chain_num));
if ~exist(workdir, 'dir'), mkdir(workdir); end
cd(workdir);

fprintf('Station %s, Chain %d/10, Hidden: %s (%s)\n', station_name, chain_num, hide_obs, tag);
fprintf('Working directory: %s\n', workdir);
fprintf('Started: %s\n\n', datestr(now));

load(fullfile(base, 'DATA', 'sta_datapack.mat'), 'sta');
idx_sta = find(contains({sta.name}, station_name, 'IgnoreCase', true));
if isempty(idx_sta), error('Station %s not found', station_name); end
station = sta(idx_sta(1));

data = struct();
hidden_data = struct();

if strcmpi(hide_obs, 'hvsr')
    if isfield(station.hvsr, 'f') && ~isempty(station.hvsr.f)
        hidden_data.hvsr.f = station.hvsr.f(:);
        hidden_data.hvsr.obs = station.hvsr.obs(:);
        hidden_data.hvsr.sig = station.hvsr.sig(:);
        fprintf('HVSR: HIDDEN (%d pts)\n', length(hidden_data.hvsr.f));
    end
else
    if isfield(station.hvsr, 'f') && ~isempty(station.hvsr.f)
        data.hvsr.f = station.hvsr.f(:);
        data.hvsr.obs = station.hvsr.obs(:);
        data.hvsr.sig = station.hvsr.sig(:);
        fprintf('HVSR: %d pts, sig=[%.6f, %.6f]\n', length(data.hvsr.f), min(data.hvsr.sig), max(data.hvsr.sig));
    end
end

if strcmpi(hide_obs, 'ellip')
    if isfield(station.ellip, 'T') && ~isempty(station.ellip.T)
        hidden_data.ellip.T = station.ellip.T(:);
        hidden_data.ellip.obs = station.ellip.obs(:);
        hidden_data.ellip.sig = station.ellip.sig(:);
        fprintf('Ellip: HIDDEN (%d pts)\n', length(hidden_data.ellip.T));
    end
else
    if isfield(station.ellip, 'T') && ~isempty(station.ellip.T)
        data.ellip.T = station.ellip.T(:);
        data.ellip.obs = station.ellip.obs(:);
        data.ellip.sig = station.ellip.sig(:);
        fprintf('Ellip: %d pts, sig=[%.6f, %.6f]\n', length(data.ellip.T), min(data.ellip.sig), max(data.ellip.sig));
    end
end

if isfield(station.cph, 'T') && ~isempty(station.cph.T)
    data.cph.T = station.cph.T(:);
    data.cph.obs = station.cph.obs(:);
    data.cph.sig = station.cph.sig(:);
    fprintf('Cph: %d pts, sig=[%.6f, %.6f]\n', length(data.cph.T), min(data.cph.sig), max(data.cph.sig));
end

if strcmpi(hide_obs, 'ugr')
    if isfield(station.ugr, 'T') && ~isempty(station.ugr.T)
        hidden_data.ugr.T = station.ugr.T(:);
        hidden_data.ugr.obs = station.ugr.obs(:);
        hidden_data.ugr.sig = station.ugr.sig(:);
        fprintf('Ugr: HIDDEN (%d pts)\n', length(hidden_data.ugr.T));
    end
else
    if isfield(station.ugr, 'T') && ~isempty(station.ugr.T)
        data.ugr.T = station.ugr.T(:);
        data.ugr.obs = station.ugr.obs(:);
        data.ugr.sig = station.ugr.sig(:);
        fprintf('Ugr: %d pts, sig=[%.6f, %.6f]\n', length(data.ugr.T), min(data.ugr.sig), max(data.ugr.sig));
    end
end

active_fields = fieldnames(data);
fprintf('\nActive observables: %d (', length(active_fields));
fprintf('%s ', active_fields{:});
fprintf(')\nHidden: %s\n\n', hide_obs);

prior = c1_define_hbi_prior(data);
prior.mcmc.n_iterations = 30000;
prior.mcmc.burn_in = 20000;
prior.mcmc.thin = 25;
prior.mcmc.tau_cooldown = 20000;
prior.mcmc.n_chains = 1;
prior.mcmc.base_seed = 90000 + chain_num * 1000;
prior.noise.use_correlated = false;

fprintf('MCMC: %d iter, burn=%d, thin=%d, seed=%d\n\n', ...
    prior.mcmc.n_iterations, prior.mcmc.burn_in, prior.mcmc.thin, prior.mcmc.base_seed);

t0 = tic;
[results, accept_info] = c8_run_multi_chain(data, prior);
elapsed = toc(t0);

results.station = station;
results.data = data;
results.hidden_data = hidden_data;
results.hidden_obs = hide_obs;
results.hide_tag = tag;
results.run_tag = ['v3_' tag];
results.elapsed_seconds = elapsed;

outfile = sprintf('hbi_uncorr_%s_%s_chain%02d.mat', station_name, tag, chain_num);
save(fullfile(workdir, outfile), 'results', 'accept_info', 'data', 'prior', 'hidden_data', '-v7.3');
fprintf('Saved: %s\n', outfile);
fprintf('Elapsed: %.1f hr\n', elapsed/3600);
exit;
