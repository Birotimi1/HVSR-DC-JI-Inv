addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/Mod1_forward_models');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/AGU_models/functions');
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

model = [0.015,1.50,0.22,1.50; 0.040,1.50,0.42,1.60; 0.200,1.73,0.75,1.80; 0.750,2.82,1.60,2.30; 3.500,5.79,3.25,2.70; 7.000,6.10,3.50,2.75; 12.00,6.35,3.70,2.80; 14.00,6.65,3.90,2.85; 18.00,7.21,4.25,3.00; 0.000,7.60,4.50,3.10];
f_obs = logspace(log10(0.2), log10(25), 80)';

nf = 200; fmin = 0.1; fmax = 30.0; nmr = 10; nml = 10; nks = 500;

fmin_use = min(fmin, min(f_obs) * 0.9);
fmax_use = max(fmax, max(f_obs) * 1.1);
fprintf('fmin_use=%.4f, fmax_use=%.4f\n', fmin_use, fmax_use);

[freq_calc, hvsr_calc] = calc_HVf_SW_BW(model, nf, fmin_use, fmax_use, nmr, nml, nks);
fprintf('calc returned: %d points, %d NaN\n', length(freq_calc), sum(isnan(hvsr_calc)));

valid = isfinite(freq_calc) & isfinite(hvsr_calc) & (freq_calc > 0) & (hvsr_calc > 0);
fprintf('Valid points: %d\n', sum(valid));

fv = freq_calc(valid);
hv = hvsr_calc(valid);
[fs, si] = sort(fv);
hs = hv(si);
[fu, ui] = unique(fs);
hu = hs(ui);
fprintf('Unique valid: %d, range %.4f to %.4f\n', length(fu), min(fu), max(fu));

lfc = log10(fu);
lhc = log10(hu);
lfo = log10(f_obs);
fprintf('log calc range: %.4f to %.4f\n', min(lfc), max(lfc));
fprintf('log obs range:  %.4f to %.4f\n', min(lfo), max(lfo));

hvsr_pred = nan(length(f_obs), 1);
for i = 1:length(f_obs)
    if lfo(i) >= min(lfc) && lfo(i) <= max(lfc)
        v = interp1(lfc, lhc, lfo(i), 'pchip');
        if isfinite(v), hvsr_pred(i) = 10^v; end
    end
end
fprintf('Interpolated: %d / %d\n', sum(isfinite(hvsr_pred)), length(f_obs));

fprintf('\nnf=200 vs nf=100 difference?\n');
[freq2, hvsr2] = calc_HVf_SW_BW(model, 100, 0.1, 30, 10, 10, 1000);
fprintf('nf=100: %d pts, %d NaN\n', length(freq2), sum(isnan(hvsr2)));

[freq3, hvsr3] = calc_HVf_SW_BW(model, 200, 0.1, 30, 10, 10, 500);
fprintf('nf=200: %d pts, %d NaN\n', length(freq3), sum(isnan(hvsr3)));
