addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/Mod1_forward_models');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/AGU_models/functions');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/functions');
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

model = [0.015,1.50,0.22,1.50; 0.040,1.50,0.42,1.60; 0.200,1.73,0.75,1.80; 0.750,2.82,1.60,2.30; 3.500,5.79,3.25,2.70; 7.000,6.10,3.50,2.75; 12.00,6.35,3.70,2.80; 14.00,6.65,3.90,2.85; 18.00,7.21,4.25,3.00; 0.000,7.60,4.50,3.10];

[freq_calc, hvsr_calc] = calc_HVf_SW_BW(model, 100, 0.1, 30, 10, 10, 1000);
fprintf('freq size: %d x %d\n', size(freq_calc,1), size(freq_calc,2));
fprintf('hvsr size: %d x %d\n', size(hvsr_calc,1), size(hvsr_calc,2));
fprintf('NaN count in freq: %d\n', sum(isnan(freq_calc(:))));
fprintf('NaN count in hvsr: %d\n', sum(isnan(hvsr_calc(:))));
fprintf('Negative hvsr count: %d\n', sum(hvsr_calc(:) <= 0 & ~isnan(hvsr_calc(:))));
fprintf('freq range: %.4f to %.4f\n', min(freq_calc(isfinite(freq_calc))), max(freq_calc(isfinite(freq_calc))));
fprintf('hvsr range: %.4f to %.4f\n', min(hvsr_calc(isfinite(hvsr_calc) & hvsr_calc > 0)), max(hvsr_calc(isfinite(hvsr_calc))));
