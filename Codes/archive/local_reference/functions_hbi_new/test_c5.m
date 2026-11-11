% Test script for c5_perturb_theta
clear; clc;

prior = c1_define_hbi_prior();
model = c2_initialize_hbi_model(prior);

fprintf('Testing c5_perturb_theta\n');
if prior.use_hierarchical
    fprintf('Mode: Hierarchical Bayesian (Gaussian priors)\n\n');
else
    fprintf('Mode: Standard MCMC (Uniform priors)\n\n');
end

fprintf('Test 1: Single perturbation\n');
[theta_new, is_valid, idx] = c5_perturb_theta(model.theta, prior);
fprintf('Perturbed parameter: %s (index %d)\n', prior.param_names{idx}, idx);
fprintf('Old value: %.4f\n', model.theta(idx));
fprintf('New value: %.4f\n', theta_new(idx));
fprintf('Change: %.4f\n', theta_new(idx) - model.theta(idx));
fprintf('is_valid: %d\n\n', is_valid);

fprintf('Test 2: Acceptance rate over 1000 perturbations\n');
n_test = 1000;
valid_count = 0;
perturb_counts = zeros(prior.n_params, 1);
valid_by_param = zeros(prior.n_params, 1);

for i = 1:n_test
    [theta_new, is_valid, idx] = c5_perturb_theta(model.theta, prior);
    perturb_counts(idx) = perturb_counts(idx) + 1;
    if is_valid
        valid_count = valid_count + 1;
        valid_by_param(idx) = valid_by_param(idx) + 1;
    end
end

fprintf('Overall acceptance rate: %.1f%%\n\n', 100 * valid_count / n_test);
fprintf('Per-parameter statistics:\n');
fprintf('%-6s  %8s  %8s  %8s\n', 'Param', 'Count', 'Valid', 'Rate');
for i = 1:prior.n_params
    if perturb_counts(i) > 0
        rate = 100 * valid_by_param(i) / perturb_counts(i);
    else
        rate = 0;
    end
    fprintf('%-6s  %8d  %8d  %7.1f%%\n', prior.param_names{i}, ...
        perturb_counts(i), valid_by_param(i), rate);
end

fprintf('\nTest 3: Perturbation distribution for Vs1\n');
n_pert = 500;
perturbations = zeros(n_pert, 1);
theta_test = model.theta;

for i = 1:n_pert
    [theta_new, ~, idx] = c5_perturb_theta(theta_test, prior);
    while idx ~= 6
        [theta_new, ~, idx] = c5_perturb_theta(theta_test, prior);
    end
    perturbations(i) = theta_new(6) - theta_test(6);
end

fprintf('Mean perturbation: %.4f (should be ~0)\n', mean(perturbations));
fprintf('Std perturbation: %.4f\n', std(perturbations));
expected_std = prior.step_size(6) * 2 / sqrt(12);
fprintf('Expected std (Uniform proposal): %.4f\n', expected_std);

figure('Position', [100, 100, 1200, 400]);

subplot(1,3,1);
histogram(perturbations, 30, 'Normalization', 'pdf');
hold on;
x = linspace(-prior.step_size(6), prior.step_size(6), 100);
half_width = prior.step_size(6);
y = ones(size(x)) / (2 * half_width);
plot(x, y, 'r-', 'LineWidth', 2);
xlabel('Perturbation');
ylabel('Density');
title('Vs1 Perturbation Distribution');
legend('Observed', sprintf('Expected U(-%.3f, %.3f)', half_width, half_width), 'Location', 'best');
grid on;

subplot(1,3,2);
valid_rate = 100 * valid_by_param ./ max(perturb_counts, 1);
bar(valid_rate);
set(gca, 'XTick', 1:prior.n_params, 'XTickLabel', prior.param_names);
xtickangle(45);
ylabel('Valid Rate (%)');
title('Constraint Satisfaction by Parameter');
ylim([0 100]);
grid on;

subplot(1,3,3);
n_steps = 200;
trace = zeros(n_steps, 1);
theta_walk = model.theta;
trace(1) = theta_walk(6);

for i = 2:n_steps
    [theta_new, is_valid, idx] = c5_perturb_theta(theta_walk, prior);
    if is_valid && idx == 6
        theta_walk = theta_new;
    end
    trace(i) = theta_walk(6);
end

plot(1:n_steps, trace, 'b-', 'LineWidth', 1);
hold on;
yline(model.theta(6), 'r--', 'LineWidth', 1.5);
yline(prior.hard_min(6), 'k:', 'LineWidth', 1);
yline(prior.hard_max(6), 'k:', 'LineWidth', 1);
xlabel('Step');
ylabel('Vs1 (km/s)');
title('Random Walk Trace (Vs1 only)');
legend('Trace', 'Initial', 'Bounds', 'Location', 'best');
grid on;

if prior.use_hierarchical
    mode_str = 'Hierarchical';
else
    mode_str = 'Uniform Prior';
end
sgtitle(sprintf('c5\\_perturb\\_theta Validation (%s mode)', mode_str));

fprintf('\nTest complete.\n');