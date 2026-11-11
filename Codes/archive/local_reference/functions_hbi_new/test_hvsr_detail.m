addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/Mod1_forward_models');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/AGU_models/functions');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/functions');
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

model = [0.015,1.50,0.22,1.50; 0.040,1.50,0.42,1.60; 0.200,1.73,0.75,1.80; 0.750,2.82,1.60,2.30; 3.500,5.79,3.25,2.70; 7.000,6.10,3.50,2.75; 12.00,6.35,3.70,2.80; 14.00,6.65,3.90,2.85; 18.00,7.21,4.25,3.00; 0.000,7.60,4.50,3.10];

fprintf('Test: calc_HVf_SW_BW output inspection\n');
[freq_calc, hvsr_calc] = calc_HVf_SW_BW(model, 100, 0.1, 30, 10, 10, 1000);
fprintf('freq_calc: size=%dx%d, min=%.4f, max=%.4f\n', size(freq_calc,1), size(freq_calc,2), min(freq_calc), max(freq_calc));
fprintf('hvsr_calc: size=%dx%d, min=%.4f, max=%.4f\n', size(hvsr_calc,1), size(hvsr_calc,2), min(hvsr_calc), max(hvsr_calc));
fprintf('Any NaN in freq? %d\n', any(isnan(freq_calc)));
fprintf('Any NaN in hvsr? %d\n', any(isnan(hvsr_calc)));
fprintf('Any negative freq? %d\n', any(freq_calc <= 0));
fprintf('Any negative hvsr? %d\n', any(hvsr_calc <= 0));
fprintf('First 5 freq: '); fprintf('%.4f ', freq_calc(1:min(5,end))); fprintf('\n');
fprintf('Last 5 freq:  '); fprintf('%.4f ', freq_calc(max(1,end-4):end)); fprintf('\n');
fprintf('First 5 hvsr: '); fprintf('%.4f ', hvsr_calc(1:min(5,end))); fprintf('\n');

f_obs = logspace(log10(0.2), log10(25), 80)';
fprintf('\nObs freq range: %.4f to %.4f\n', min(f_obs), max(f_obs));
fprintf('Calc freq range: %.4f to %.4f\n', min(freq_calc), max(freq_calc));
fprintf('Obs min >= calc min? %d\n', min(f_obs) >= min(freq_calc));
fprintf('Obs max <= calc max? %d\n', max(f_obs) <= max(freq_calc));

log_fc = log10(freq_calc(:));
log_hc = log10(hvsr_calc(:));
log_fo = log10(f_obs);
n_interp = 0;
for i = 1:length(f_obs)
    if log_fo(i) >= min(log_fc) && log_fo(i) <= max(log_fc)
        val = interp1(log_fc, log_hc, log_fo(i), 'pchip');
        if isfinite(val)
            n_interp = n_interp + 1;
        end
    end
end
fprintf('Successfully interpolated: %d / %d\n', n_interp, length(f_obs));
