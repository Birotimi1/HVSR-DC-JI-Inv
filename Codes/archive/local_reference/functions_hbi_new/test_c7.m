% Test script for c7_gibbs_update_Sigma_theta
clear; clc;

prior = c1_define_hbi_prior();
model = c2_initialize_hbi_model(prior);

fprintf('Testing c7_gibbs_update_Sigma_theta\n\n');

% Test 1: Single update
fprintf('Test 1: Single Gibbs update\n');
Sigma_new = c7_gibbs_update_Sigma_theta(model.theta, model.mu_theta, prior);

fprintf('  Diagonal elements (variances):\n');
fprintf('  %-6s  %12s  %12s\n', 'Param', 'Old Var', 'New Var');
for i = 1:prior.n_params
    fprintf('  %-6s  %12.6f  %12.6f\n', prior.param_names{i}, ...
        model.Sigma_theta(i,i), Sigma_new(i,i));
end

% Check positive definiteness
[~, p] = chol(Sigma_new);
fprintf('\n  Positive definite: %s\n', string(p == 0));

% Test 2: Multiple samples - check distribution of variances
fprintf('\nTest 2: Distribution of variance samples (500 draws)\n');
n_samples = 500;
var_samples = zeros(prior.n_params, n_samples);

for i = 1:n_samples
    Sigma_sample = c7_gibbs_update_Sigma_theta(model.theta, model.mu_theta, prior);
    var_samples(:, i) = diag(Sigma_sample);
end

fprintf('  %-6s  %12s  %12s  %12s\n', 'Param', 'Psi_0 diag', 'mean(var)', 'std(var)');
for i = 1:prior.n_params
    fprintf('  %-6s  %12.6f  %12.6f  %12.6f\n', prior.param_names{i}, ...
        prior.Psi_0(i,i), mean(var_samples(i,:)), std(var_samples(i,:)));
end

% Test 3: Effect of theta far from mu_theta
fprintf('\nTest 3: Effect of theta far from mu_theta\n');
theta_far = model.mu_theta + 2 * sqrt(diag(prior.Psi_0));
theta_far = min(theta_far, prior.hard_max - 0.01);

Sigma_far = c7_gibbs_update_Sigma_theta(theta_far, model.mu_theta, prior);
fprintf('  When theta is 2 std away from mu_theta:\n');
fprintf('  %-6s  %12s  %12s  %12s\n', 'Param', 'Psi_0 diag', 'New Var', 'Ratio');
for i = 1:prior.n_params
    fprintf('  %-6s  %12.6f  %12.6f  %12.2f\n', prior.param_names{i}, ...
        prior.Psi_0(i,i), Sigma_far(i,i), Sigma_far(i,i)/prior.Psi_0(i,i));
end

% Visualization
figure('Position', [100, 100, 1200, 400]);

% Plot 1: Histogram of variance for Vs1
subplot(1,3,1);
param_idx = 6;
histogram(var_samples(param_idx, :), 30, 'Normalization', 'pdf');
hold on;
xline(prior.Psi_0(param_idx, param_idx), 'r--', 'LineWidth', 2);
xline(mean(var_samples(param_idx,:)), 'g-', 'LineWidth', 2);
xlabel(sprintf('Var(%s)', prior.param_names{param_idx}));
ylabel('Density');
title(sprintf('Variance Samples for %s', prior.param_names{param_idx}));
legend('Samples', 'Psi\_0', 'Mean', 'Location', 'best');
grid on;

% Plot 2: Compare old vs new covariance matrix
subplot(1,3,2);
imagesc(Sigma_new);
colorbar;
set(gca, 'XTick', 1:11, 'XTickLabel', prior.param_names);
set(gca, 'YTick', 1:11, 'YTickLabel', prior.param_names);
xtickangle(45);
title('Sampled Sigma\_theta');
axis square;

% Plot 3: Ratio of sampled variance to prior variance
subplot(1,3,3);
mean_var = mean(var_samples, 2);
ratio = mean_var ./ diag(prior.Psi_0);
bar(ratio);
hold on;
yline(1, 'r--', 'LineWidth', 1.5);
set(gca, 'XTick', 1:prior.n_params, 'XTickLabel', prior.param_names);
xtickangle(45);
ylabel('mean(sampled var) / Psi\_0 diag');
title('Variance Ratio to Prior');
grid on;

sgtitle('c7\_gibbs\_update\_Sigma\_theta Visualization');

fprintf('\nTest complete.\n');