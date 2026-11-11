% Test script for c6_gibbs_update_mu_theta
clear; clc;

prior = c1_define_hbi_prior();
model = c2_initialize_hbi_model(prior);

fprintf('Testing c6_gibbs_update_mu_theta\n\n');

if ~prior.use_hierarchical
    fprintf('WARNING: use_hierarchical = false\n');
    fprintf('Gibbs updates for mu_theta only apply in hierarchical mode.\n');
    fprintf('Set prior.use_hierarchical = true in c1 to test this function.\n');
    return;
end

fprintf('Test 1: Single Gibbs update\n');
mu_new = c6_gibbs_update_mu_theta(model.theta, model.Sigma_theta, prior);
fprintf('%-6s  %10s  %10s  %10s\n', 'Param', 'theta', 'mu_old', 'mu_new');
for i = 1:prior.n_params
    fprintf('%-6s  %10.4f  %10.4f  %10.4f\n', ...
        prior.param_names{i}, model.theta(i), model.mu_theta(i), mu_new(i));
end

fprintf('\nTest 2: Distribution of mu_theta samples (1000 draws)\n');
n_samples = 1000;
mu_samples = zeros(prior.n_params, n_samples);
for i = 1:n_samples
    mu_samples(:, i) = c6_gibbs_update_mu_theta(model.theta, model.Sigma_theta, prior);
end

fprintf('%-6s  %10s  %10s  %10s  %10s\n', 'Param', 'theta', 'mean(mu)', 'std(mu)', 'exp_std');
for i = 1:prior.n_params
    expected_std = sqrt(model.Sigma_theta(i,i));
    fprintf('%-6s  %10.4f  %10.4f  %10.4f  %10.4f\n', ...
        prior.param_names{i}, model.theta(i), mean(mu_samples(i,:)), ...
        std(mu_samples(i,:)), expected_std);
end

fprintf('\nTest 3: Bounds enforcement\n');
n_truncated = 0;
for i = 1:prior.n_params
    at_min = sum(mu_samples(i,:) == prior.hard_min(i));
    at_max = sum(mu_samples(i,:) == prior.hard_max(i));
    if at_min > 0 || at_max > 0
        fprintf('%s: %d at min, %d at max (truncation active)\n', ...
            prior.param_names{i}, at_min, at_max);
        n_truncated = n_truncated + at_min + at_max;
    end
end
if n_truncated == 0
    fprintf('No samples hit bounds (theta well within bounds).\n');
else
    fprintf('Total truncated samples: %d / %d\n', n_truncated, n_samples * prior.n_params);
end

figure('Position', [100, 100, 1200, 400]);

subplot(1,3,1);
param_idx = 6;
histogram(mu_samples(param_idx, :), 30, 'Normalization', 'pdf');
hold on;
sigma_i = sqrt(model.Sigma_theta(param_idx, param_idx));
x = linspace(model.theta(param_idx) - 4*sigma_i, model.theta(param_idx) + 4*sigma_i, 100);
y = normpdf(x, model.theta(param_idx), sigma_i);
plot(x, y, 'r-', 'LineWidth', 2);
xline(model.theta(param_idx), 'g-', 'LineWidth', 2);
xline(prior.hard_min(param_idx), 'k:', 'LineWidth', 1.5);
xline(prior.hard_max(param_idx), 'k:', 'LineWidth', 1.5);
xlabel(sprintf('%s (%s)', prior.param_names{param_idx}, prior.param_units{param_idx}));
ylabel('Density');
title(sprintf('mu\\_%s Samples', prior.param_names{param_idx}));
legend('Samples', sprintf('N(%.2f, %.2f)', model.theta(param_idx), sigma_i), ...
    'theta', 'Bounds', 'Location', 'best');
grid on;

subplot(1,3,2);
sample_means = mean(mu_samples, 2);
sample_stds = std(mu_samples, 0, 2);
x = 1:prior.n_params;
errorbar(x - 0.15, model.theta, zeros(size(model.theta)), 'bo', 'MarkerSize', 8, 'LineWidth', 1.5);
hold on;
errorbar(x + 0.15, sample_means, sample_stds, 'rs', 'MarkerSize', 8, 'LineWidth', 1.5);
set(gca, 'XTick', x, 'XTickLabel', prior.param_names);
xtickangle(45);
ylabel('Value');
title('theta vs Sampled mu\_theta');
legend('theta', 'mean(mu) +/- std', 'Location', 'best');
grid on;

subplot(1,3,3);
scatter(mu_samples(1,:), mu_samples(6,:), 10, 'b', 'filled', 'MarkerFaceAlpha', 0.3);
hold on;
plot(model.theta(1), model.theta(6), 'r+', 'MarkerSize', 15, 'LineWidth', 2);
xlabel('mu\_h1 (km)');
ylabel('mu\_Vs1 (km/s)');
title('2D Scatter: mu\_h1 vs mu\_Vs1');
legend('Samples', 'theta', 'Location', 'best');
grid on;

sgtitle('c6\_gibbs\_update\_mu\_theta Validation');

fprintf('\nTest complete.\n');