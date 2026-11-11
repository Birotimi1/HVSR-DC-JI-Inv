addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/Mod1_forward_models');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/AGU_models/functions');
addpath('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/functions');

bin_path = '/expanse/lustre/projects/syu127/brotimi/Inversion/bin';
setenv('PATH', [bin_path, ':/usr/bin:/bin:/usr/sbin:/sbin']);

fprintf('Testing HVf binary...\n');
[s, r] = system('which HVf');
fprintf('which HVf: status=%d, result=%s\n', s, strtrim(r));

model = [0.015, 1.50, 0.22, 1.50; 0.040, 1.50, 0.42, 1.60; 0.200, 1.73, 0.75, 1.80; 0.750, 2.82, 1.60, 2.30; 3.500, 5.79, 3.25, 2.70; 7.000, 6.10, 3.50, 2.75; 12.00, 6.35, 3.70, 2.80; 14.00, 6.65, 3.90, 2.85; 18.00, 7.21, 4.25, 3.00; 0.000, 7.60, 4.50, 3.10];

fprintf('Testing calc_HVf_SW_BW...\n');
try
    [freq, hvsr] = calc_HVf_SW_BW(model, 100, 0.1, 30, 10, 10, 500);
    fprintf('Returned %d frequencies\n', length(freq));
    if ~isempty(hvsr)
        fprintf('First 5 HVSR: '); fprintf('%.3f ', hvsr(1:min(5,end))); fprintf('\n');
    else
        fprintf('HVSR is empty\n');
    end
catch ME
    fprintf('Error: %s\n', ME.message);
    for k = 1:length(ME.stack)
        fprintf('  %s line %d\n', ME.stack(k).name, ME.stack(k).line);
    end
end
