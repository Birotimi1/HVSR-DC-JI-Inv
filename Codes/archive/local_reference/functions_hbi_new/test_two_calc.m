addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/Mod1_forward_models');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/functions');
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

model = [0.015,1.50,0.22,1.50; 0.040,1.50,0.42,1.60; 0.200,1.73,0.75,1.80; 0.750,2.82,1.60,2.30; 3.500,5.79,3.25,2.70; 7.000,6.10,3.50,2.75; 12.00,6.35,3.70,2.80; 14.00,6.65,3.90,2.85; 18.00,7.21,4.25,3.00; 0.000,7.60,4.50,3.10];

fprintf('Using: %s\n', which('calc_HVf_SW_BW'));
[f1, h1] = calc_HVf_SW_BW(model, 100, 0.1, 30, 10, 10, 1000);
fprintf('Codes/functions version: freq %dx%d, hvsr %dx%d, NaN=%d\n', size(f1,1), size(f1,2), size(h1,1), size(h1,2), sum(isnan(h1(:))));

rmpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/functions');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/AGU_models/functions');
fprintf('Using: %s\n', which('calc_HVf_SW_BW'));
[f2, h2] = calc_HVf_SW_BW(model, 100, 0.1, 30, 10, 10, 1000);
fprintf('AGU/functions version:   freq %dx%d, hvsr %dx%d, NaN=%d\n', size(f2,1), size(f2,2), size(h2,1), size(h2,2), sum(isnan(h2(:))));

fprintf('\nAre outputs identical? %d\n', isequal(f1,f2) && isequal(h1,h2));

rmpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/AGU_models/functions');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/functions');

f_obs = logspace(log10(0.2), log10(25), 80)';
cfg.hvsr.nf = 100; cfg.hvsr.fmin = 0.1; cfg.hvsr.fmax = 30;
cfg.hvsr.nmr = 10; cfg.hvsr.nml = 10; cfg.hvsr.nks = 1000;

fprintf('\nforward_hvsr_dfa with Codes/functions on path:\n');
[hv, ~, st] = forward_hvsr_dfa(model, f_obs, cfg);
fprintf('  status=%d, valid=%d/%d\n', st, sum(isfinite(hv)), length(hv));

rmpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/functions');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/AGU_models/functions');

fprintf('\nforward_hvsr_dfa with AGU/functions on path:\n');
[hv2, ~, st2] = forward_hvsr_dfa(model, f_obs, cfg);
fprintf('  status=%d, valid=%d/%d\n', st2, sum(isfinite(hv2)), length(hv2));
