% Test script for c4_compute_log_prior_theta
clear; clc;

prior = c1_define_hbi_prior();
model = c2_initialize_hbi_model(prior);

fprintf('Testing c4_compute_log_prior_theta\n\n');

fprintf('========================================\n');
if prior.use_hierarchical
    fprintf('MODE: HIERARCHICAL BAYESIAN (Gaussian prior)\n');
else
    fprintf('MODE: SIMPLE MCMC (Uniform prior)\n');
end
fprintf('========================================\n\n');

% Test 1: Valid theta at initial values
fprintf('Test 1: Valid theta (initial model)\n');
[log_prior, is_valid] = c4_compute_log_prior_theta(model.theta, model.mu_theta, model.Sigma_theta, prior);
fprintf('  log_prior = %.4f\n', log_prior);
fprintf('  is_valid = %d\n', is_valid);
if ~prior.use_hierarchical
    fprintf('  (Uniform prior: log_prior = 0 for all valid models)\n');
end
fprintf('\n');

% Test 2: Theta at mu_theta (only meaningful for Gaussian)
if prior.use_hierarchical
    fprintf('Test 2: Theta exactly at mu_theta\n');
    [log_prior_max, is_valid] = c4_compute_log_prior_theta(model.mu_theta, model.mu_theta, model.Sigma_theta, prior);
    fprintf('  log_prior = %.4f (maximum possible for Gaussian)\n', log_prior_max);
    fprintf('  is_valid = %d\n\n', is_valid);
else
    fprintf('Test 2: Skipped (not applicable for uniform prior)\n\n');
    log_prior_max = 0;
end

% Test 3: Theta outside bounds
fprintf('Test 3: Theta outside bounds (h1 = -0.1)\n');
theta_bad = model.theta;
theta_bad(1) = -0.1;
[log_prior, is_valid] = c4_compute_log_prior_theta(theta_bad, model.mu_theta, model.Sigma_theta, prior);
fprintf('  log_prior = %.4f\n', log_prior);
fprintf('  is_valid = %d (should be 0)\n\n', is_valid);

% Test 4: Velocity monotonicity violated
fprintf('Test 4: Velocity monotonicity violated (Vs2 < Vs1)\n');
theta_bad = model.theta;
theta_bad(7) = 0.3;
[log_prior, is_valid] = c4_compute_log_prior_theta(theta_bad, model.mu_theta, model.Sigma_theta, prior);
fprintf('  log_prior = %.4f\n', log_prior);
fprintf('  is_valid = %d (should be 0)\n\n', is_valid);

% Test 5: Perturbed theta (only meaningful for Gaussian)
if prior.use_hierarchical
    fprintf('Test 5: Perturbed theta (1 std away from mean)\n');
    theta_pert = model.mu_theta + sqrt(diag(model.Sigma_theta));
    theta_pert = max(theta_pert, prior.hard_min + 0.01);
    theta_pert = min(theta_pert, prior.hard_max - 0.01);
    for i = 7:11
        if theta_pert(i) < theta_pert(i-1)
            theta_pert(i) = theta_pert(i-1) + 0.01;
        end
    end
    [log_prior_pert, is_valid] = c4_compute_log_prior_theta(theta_pert, model.mu_theta, model.Sigma_theta, prior);
    fprintf('  log_prior = %.4f\n', log_prior_pert);
    fprintf('  is_valid = %d\n', is_valid);
    fprintf('  Difference from max: %.4f (should be negative)\n\n', log_prior_pert - log_prior_max);
else
    fprintf('Test 5: Perturbed theta\n');
    theta_pert = model.theta;
    theta_pert(1) = theta_pert(1) + 0.05;
    theta_pert(6) = theta_pert(6) + 0.1;
    for i = 7:11
        if theta_pert(i) < theta_pert(i-1)
            theta_pert(i) = theta_pert(i-1) + 0.01;
        end
    end
    [log_prior_pert, is_valid] = c4_compute_log_prior_theta(theta_pert, [], [], prior);
    fprintf('  log_prior = %.4f (should be 0 for uniform)\n', log_prior_pert);
    fprintf('  is_valid = %d\n\n', is_valid);
end

% Test 6: Different Sigma_theta (only for Gaussian)
if prior.use_hierarchical
    fprintf('Test 6: Smaller Sigma_theta (tighter prior)\n');
    Sigma_small = model.Sigma_theta * 0.1;
    [log_prior_tight, is_valid] = c4_compute_log_prior_theta(model.mu_theta, model.mu_theta, Sigma_small, prior);
    fprintf('  log_prior with tight prior = %.4f\n', log_prior_tight);
    fprintf('  log_prior with original = %.4f\n', log_prior_max);
    fprintf('  Tighter prior gives higher density at mean\n\n');
else
    fprintf('Test 6: Skipped (Sigma_theta not used in uniform mode)\n\n');
end

% Visualization
if prior.use_hierarchical
    figure('Position', [100, 100, 1000, 400]);
    mode_str = 'Hierarchical Bayesian (Gaussian)';
    
    % Plot 1: Prior density vs perturbation for Vs1
    subplot(1,2,1);
    n_test = 50;
    param_idx = 6;
    param_range = linspace(prior.hard_min(param_idx), prior.hard_max(param_idx), n_test);
    log_priors = zeros(n_test, 1);
    
    for i = 1:n_test
        theta_test = model.mu_theta;
        theta_test(param_idx) = param_range(i);
        if param_idx >= 6
            for j = param_idx+1:11
                if theta_test(j) < theta_test(j-1)
                    theta_test(j) = theta_test(j-1) + 0.01;
                end
            end
        end
        [log_priors(i), ~] = c4_compute_log_prior_theta(theta_test, model.mu_theta, model.Sigma_theta, prior);
    end
    
    plot(param_range, log_priors, 'b-', 'LineWidth', 2);
    hold on;
    xline(model.mu_theta(param_idx), 'r--', 'LineWidth', 1.5);
    xline(prior.hard_min(param_idx), 'k:', 'LineWidth', 1);
    xline(prior.hard_max(param_idx), 'k:', 'LineWidth', 1);
    xlabel(sprintf('%s (%s)', prior.param_names{param_idx}, prior.param_units{param_idx}));
    ylabel('Log Prior');
    title(sprintf('Log Prior vs %s (Gaussian)', prior.param_names{param_idx}));
    legend('Log Prior', 'Mean', 'Bounds', 'Location', 'best');
    grid on;
    
    % Plot 2: 2D prior density for h1 vs Vs1
    subplot(1,2,2);
    n_grid = 30;
    h1_range = linspace(prior.hard_min(1), prior.hard_max(1), n_grid);
    vs1_range = linspace(prior.hard_min(6), prior.hard_max(6), n_grid);
    log_prior_2d = zeros(n_grid, n_grid);
    
    for i = 1:n_grid
        for j = 1:n_grid
            theta_test = model.mu_theta;
            theta_test(1) = h1_range(i);
            theta_test(6) = vs1_range(j);
            for k = 7:11
                if theta_test(k) < theta_test(k-1)
                    theta_test(k) = theta_test(k-1) + 0.01;
                end
            end
            [log_prior_2d(j,i), ~] = c4_compute_log_prior_theta(theta_test, model.mu_theta, model.Sigma_theta, prior);
        end
    end
    
    imagesc(h1_range, vs1_range, log_prior_2d);
    hold on;
    plot(model.mu_theta(1), model.mu_theta(6), 'r+', 'MarkerSize', 15, 'LineWidth', 2);
    colorbar;
    set(gca, 'YDir', 'normal');
    xlabel('h1 (km)');
    ylabel('Vs1 (km/s)');
    title('Log Prior: h1 vs Vs1 (Gaussian)');
    
else
    figure('Position', [100, 100, 500, 400]);
    mode_str = 'Simple MCMC (Uniform)';
    
    % Plot: Uniform prior - just show bounds
    n_test = 50;
    param_idx = 6;
    param_range = linspace(prior.hard_min(param_idx)-0.2, prior.hard_max(param_idx)+0.2, n_test);
    log_priors = zeros(n_test, 1);
    
    for i = 1:n_test
        theta_test = model.theta;
        theta_test(param_idx) = param_range(i);
        for j = param_idx+1:11
            if theta_test(j) < theta_test(j-1)
                theta_test(j) = theta_test(j-1) + 0.01;
            end
        end
        [log_priors(i), ~] = c4_compute_log_prior_theta(theta_test, [], [], prior);
    end
    
    plot(param_range, log_priors, 'b-', 'LineWidth', 2);
    hold on;
    xline(prior.hard_min(param_idx), 'r--', 'LineWidth', 1.5);
    xline(prior.hard_max(param_idx), 'r--', 'LineWidth', 1.5);
    xlabel(sprintf('%s (%s)', prior.param_names{param_idx}, prior.param_units{param_idx}));
    ylabel('Log Prior');
    title(sprintf('Log Prior vs %s (Uniform)', prior.param_names{param_idx}));
    legend('Log Prior', 'Bounds', 'Location', 'best');
    ylim([-10 1]);
    grid on;
end

sgtitle(sprintf('c4\\_compute\\_log\\_prior\\_theta [%s]', mode_str));

fprintf('Test complete.\n');