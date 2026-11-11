% Test script for c8_gibbs_update_sigma_e
clear; clc;

% Add paths
base_path = '/Users/birotimi/Library/CloudStorage/OneDrive-SyracuseUniversity/Desktop/PHD/HVSR-project/HVSR-Joint-Inversion/Codes';
addpath(genpath(base_path));

prior = c1_define_hbi_prior();
model = c2_initialize_hbi_model(prior);

% Load station data
datapack_path = '/Users/birotimi/Library/CloudStorage/OneDrive-SyracuseUniversity/Desktop/PHD/HVSR-project/HVSR-Joint-Inversion/DATA/sta_datapack.mat';
load(datapack_path, 'sta');
idx_w21 = find(contains({sta.name}, 'W21', 'IgnoreCase', true));
data = sta(idx_w21(1));

fprintf('Testing c8_gibbs_update_sigma_e\n\n');

% Compute likelihood to get predictions
fprintf('Computing forward model...\n');
[~, ~, pred] = c3_compute_likelihood(model.theta, model.sigma_e, data, prior);

% Test 1: Single update
fprintf('\nTest 1: Single Gibbs update\n');
sigma_e_new = c8_gibbs_update_sigma_e(pred, data, prior);
fprintf('  %-12s  %10s  %10s\n', 'Data Type', 'Old sigma', 'New sigma');
for i = 1:prior.noise.n_noise
    fprintf('  %-12s  %10.4f  %10.4f\n', prior.noise.names{i}, model.sigma_e(i), sigma_e_new(i));
end

% Compute residual statistics
fprintf('\nResidual statistics:\n');
if ~isempty(pred.hvsr)
    valid = isfinite(data.hvsr.obs) & isfinite(pred.hvsr);
    res = data.hvsr.obs(valid) - pred.hvsr(valid);
    fprintf('  HVSR:   N=%d, RMS=%.4f\n', sum(valid), sqrt(mean(res.^2)));
end
if ~isempty(pred.ellip)
    valid = isfinite(data.ellip.obs) & isfinite(pred.ellip);
    res = data.ellip.obs(valid) - pred.ellip(valid);
    fprintf('  Ellip:  N=%d, RMS=%.4f\n', sum(valid), sqrt(mean(res.^2)));
end
if ~isempty(pred.cph)
    valid = isfinite(data.cph.obs) & isfinite(pred.cph);
    res = data.cph.obs(valid) - pred.cph(valid);
    fprintf('  Phase:  N=%d, RMS=%.4f\n', sum(valid), sqrt(mean(res.^2)));
end
if ~isempty(pred.ugr)
    valid = isfinite(data.ugr.obs) & isfinite(pred.ugr);
    res = data.ugr.obs(valid) - pred.ugr(valid);
    fprintf('  Group:  N=%d, RMS=%.4f\n', sum(valid), sqrt(mean(res.^2)));
end

% Test 2: Multiple samples
fprintf('\nTest 2: Distribution of sigma_e samples (500 draws)\n');
n_samples = 500;
sigma_samples = zeros(prior.noise.n_noise, n_samples);

for i = 1:n_samples
    sigma_samples(:, i) = c8_gibbs_update_sigma_e(pred, data, prior);
end

fprintf('  %-12s  %10s  %10s  %10s\n', 'Data Type', 'mean', 'std', 'prior_init');
for i = 1:prior.noise.n_noise
    fprintf('  %-12s  %10.4f  %10.4f  %10.4f\n', prior.noise.names{i}, ...
        mean(sigma_samples(i,:)), std(sigma_samples(i,:)), prior.noise.init(i));
end

% Visualization
figure('Position', [100, 100, 1200, 400]);

% Plot 1: Histogram of sigma_hvsr samples
subplot(1,3,1);
histogram(sigma_samples(1, :), 30, 'Normalization', 'pdf');
hold on;
xline(prior.noise.init(1), 'r--', 'LineWidth', 2);
xline(mean(sigma_samples(1,:)), 'g-', 'LineWidth', 2);
xlabel('sigma\_hvsr');
ylabel('Density');
title('HVSR Noise Samples');
legend('Samples', 'Prior Init', 'Mean', 'Location', 'best');
grid on;

% Plot 2: All sigma samples boxplot
subplot(1,3,2);
boxplot(sigma_samples', prior.noise.names);
hold on;
plot(1:4, prior.noise.init, 'r*', 'MarkerSize', 10, 'LineWidth', 2);
ylabel('sigma\_e');
title('Noise Parameter Distributions');
legend('Prior Init', 'Location', 'best');
grid on;

% Plot 3: Compare sampled sigma to RMS residuals
subplot(1,3,3);
rms_residuals = zeros(4, 1);
if ~isempty(pred.hvsr)
    valid = isfinite(data.hvsr.obs) & isfinite(pred.hvsr);
    rms_residuals(1) = sqrt(mean((data.hvsr.obs(valid) - pred.hvsr(valid)).^2));
end
if ~isempty(pred.ellip)
    valid = isfinite(data.ellip.obs) & isfinite(pred.ellip);
    rms_residuals(2) = sqrt(mean((data.ellip.obs(valid) - pred.ellip(valid)).^2));
end
if ~isempty(pred.cph)
    valid = isfinite(data.cph.obs) & isfinite(pred.cph);
    rms_residuals(3) = sqrt(mean((data.cph.obs(valid) - pred.cph(valid)).^2));
end
if ~isempty(pred.ugr)
    valid = isfinite(data.ugr.obs) & isfinite(pred.ugr);
    rms_residuals(4) = sqrt(mean((data.ugr.obs(valid) - pred.ugr(valid)).^2));
end

bar_data = [rms_residuals, mean(sigma_samples, 2)];
bar(bar_data);
set(gca, 'XTickLabel', {'HVSR', 'Ellip', 'Phase', 'Group'});
ylabel('Value');
title('RMS Residuals vs Sampled Sigma');
legend('RMS Residuals', 'mean(sigma\_e)', 'Location', 'best');
grid on;

sgtitle('c8\_gibbs\_update\_sigma\_e Visualization');

fprintf('\nTest complete.\n');