addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/Mod1_forward_models');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/AGU_models/functions');
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

model = [0.015,1.50,0.22,1.50; 0.040,1.50,0.42,1.60; 0.200,1.73,0.75,1.80; 0.750,2.82,1.60,2.30; 3.500,5.79,3.25,2.70; 7.000,6.10,3.50,2.75; 12.00,6.35,3.70,2.80; 14.00,6.65,3.90,2.85; 18.00,7.21,4.25,3.00; 0.000,7.60,4.50,3.10];

[f1, h1] = calc_HVf_SW_BW(model, 100, 0.1, 30, 10, 10, 1000);
nan_idx = find(isnan(h1));
fprintf('nf=100, nks=1000: NaN at indices: ');
fprintf('%d ', nan_idx);
fprintf('\n');
fprintf('NaN at frequencies: ');
fprintf('%.2f ', f1(nan_idx));
fprintf('\n');
fprintf('Max valid freq: %.2f\n', max(f1(isfinite(h1))));

[f2, h2] = calc_HVf_SW_BW(model, 100, 0.1, 30, 10, 10, 500);
nan_idx2 = find(isnan(h2));
fprintf('\nnf=100, nks=500: NaN at indices: ');
fprintf('%d ', nan_idx2);
fprintf('\n');
fprintf('NaN at frequencies: ');
fprintf('%.2f ', f2(nan_idx2));
fprintf('\n');
fprintf('Max valid freq: %.2f\n', max(f2(isfinite(h2))));

f_obs = logspace(log10(0.2), log10(25), 80)';
cfg.hvsr.nf = 100; cfg.hvsr.fmin = 0.1; cfg.hvsr.fmax = 30;
cfg.hvsr.nmr = 10; cfg.hvsr.nml = 10; cfg.hvsr.nks = 1000;
[hv, ~, st] = forward_hvsr_dfa(model, f_obs, cfg);
fprintf('\nforward_hvsr_dfa (nf=100,nks=1000): status=%d, valid=%d/%d\n', st, sum(isfinite(hv)), length(hv));

cfg.hvsr.nks = 500;
[hv2, ~, st2] = forward_hvsr_dfa(model, f_obs, cfg);
fprintf('forward_hvsr_dfa (nf=100,nks=500):  status=%d, valid=%d/%d\n', st2, sum(isfinite(hv2)), length(hv2));
