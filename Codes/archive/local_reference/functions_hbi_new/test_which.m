prior = c1_define_hbi_prior();
bin_path = prior.paths.cps_bin;
setenv('PATH', [bin_path, ':/usr/bin:/bin:/usr/sbin:/sbin']);

fwd_path = fullfile(prior.paths.base, 'Codes', 'Mod1_forward_models');
func_path = fullfile(prior.paths.base, 'AGU_models', 'functions');
codes_func = fullfile(prior.paths.base, 'Codes', 'functions');
hbi_path = fullfile(prior.paths.base, 'Codes', 'Mod5_HBI', 'functions_hbi_new');

addpath(fwd_path);
addpath(func_path);
addpath(codes_func);
addpath(hbi_path);

fprintf('forward_model:    %s\n', which('forward_model'));
fprintf('forward_hvsr_dfa: %s\n', which('forward_hvsr_dfa'));
fprintf('calc_HVf_SW_BW:   %s\n', which('calc_HVf_SW_BW'));
fprintf('calc_HVf_SW:      %s\n', which('calc_HVf_SW'));
fprintf('dispR_surf96:     %s\n', which('dispR_surf96'));

model = [0.015,1.50,0.22,1.50; 0.040,1.50,0.42,1.60; 0.200,1.73,0.75,1.80; 0.750,2.82,1.60,2.30; 3.500,5.79,3.25,2.70; 7.000,6.10,3.50,2.75; 12.00,6.35,3.70,2.80; 14.00,6.65,3.90,2.85; 18.00,7.21,4.25,3.00; 0.000,7.60,4.50,3.10];
f = logspace(log10(0.2), log10(25), 80)';

cfg.hvsr.nf = 100; cfg.hvsr.fmin = 0.1; cfg.hvsr.fmax = 30;
cfg.hvsr.nmr = 10; cfg.hvsr.nml = 10; cfg.hvsr.nks = 1000;

[hv, fout, st] = forward_hvsr_dfa(model, f, cfg);
fprintf('\nforward_hvsr_dfa status: %d\n', st);
fprintf('NaN count: %d / %d\n', sum(isnan(hv)), length(hv));
fprintf('Valid count: %d / %d\n', sum(isfinite(hv)), length(hv));
