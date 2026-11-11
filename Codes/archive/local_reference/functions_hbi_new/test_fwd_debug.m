addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/Mod1_forward_models');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/AGU_models/functions');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/functions');
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

model = [0.015,1.50,0.22,1.50; 0.040,1.50,0.42,1.60; 0.200,1.73,0.75,1.80; 0.750,2.82,1.60,2.30; 3.500,5.79,3.25,2.70; 7.000,6.10,3.50,2.75; 12.00,6.35,3.70,2.80; 14.00,6.65,3.90,2.85; 18.00,7.21,4.25,3.00; 0.000,7.60,4.50,3.10];

f = logspace(log10(0.2), log10(25), 80)';
fprintf('pwd: %s\n', pwd);

fprintf('\nTest A: calc_HVf_SW_BW direct\n');
try
    [freq, hvsr] = calc_HVf_SW_BW(model, 100, 0.1, 30, 10, 10, 500);
    fprintf('  Direct: %d points, status OK\n', length(freq));
catch ME
    fprintf('  Direct failed: %s\n', ME.message);
end

fprintf('\nTest B: forward_hvsr_dfa\n');
cfg.hvsr.nf = 100; cfg.hvsr.fmin = 0.1; cfg.hvsr.fmax = 30;
cfg.hvsr.nmr = 10; cfg.hvsr.nml = 10; cfg.hvsr.nks = 1000;
[hv, fout, st] = forward_hvsr_dfa(model, f, cfg);
fprintf('  forward_hvsr_dfa: status=%d, length=%d\n', st, length(hv));
if st ~= 0
    fprintf('  All NaN? %d\n', all(isnan(hv)));
end

fprintf('\nTest C: forward_model (HVSR only)\n');
config2.use_hvsr = true; config2.use_ellip = false;
config2.use_cph = false; config2.use_ugr = false;
config2.hvsr.nf = 100; config2.hvsr.fmin = 0.1; config2.hvsr.fmax = 30;
config2.hvsr.nmr = 10; config2.hvsr.nml = 10; config2.hvsr.nks = 1000;
config2.ellip.nf = 100; config2.disp.nmode = 0;
fwd_data.hvsr.f = f; fwd_data.hvsr.obs = ones(80,1); fwd_data.hvsr.sig = ones(80,1);
pred = forward_model(model, fwd_data, config2);
fprintf('  forward_model HVSR: status=%d, length=%d\n', pred.hvsr.status, length(pred.hvsr.val));
