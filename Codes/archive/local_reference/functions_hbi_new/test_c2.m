% Test script for c2_initialize_hbi_model
clear; clc;

prior = c1_define_hbi_prior();
model = c2_initialize_hbi_model(prior);

fprintf('Testing c2_initialize_hbi_model\n\n');

fprintf('========================================\n');
if prior.use_hierarchical
    fprintf('MODE: HIERARCHICAL BAYESIAN (Gaussian prior)\n');
else
    fprintf('MODE: SIMPLE MCMC (Uniform prior, fixed sigma_e)\n');
end
fprintf('========================================\n\n');

fprintf('Initialized theta:\n');
fprintf('%-6s  %10s  %10s\n', 'Param', 'Value', 'Unit');
for i = 1:model.n_params
    fprintf('%-6s  %10.4f  %s\n', prior.param_names{i}, model.theta(i), prior.param_units{i});
end

if prior.use_hierarchical
    fprintf('\nInitialized mu_theta:\n');
    for i = 1:model.n_params
        fprintf('%-6s  %10.4f\n', prior.param_names{i}, model.mu_theta(i));
    end
else
    fprintf('\nmu_theta: NOT USED (uniform prior mode)\n');
end

fprintf('\nInitialized sigma_e:\n');
for i = 1:model.n_noise
    fprintf('%-12s  %10.4f\n', prior.noise.names{i}, model.sigma_e(i));
end
if ~prior.use_hierarchical
    fprintf('(sigma_e will remain FIXED during MCMC)\n');
end

if prior.use_hierarchical
    fprintf('\nSigma_theta (diagonal elements):\n');
    fprintf('%.6f ', diag(model.Sigma_theta));
    fprintf('\n');
else
    fprintf('\nSigma_theta: NOT USED (uniform prior mode)\n');
end

fprintf('\nModel validation: %s\n', string(model.is_valid));
fprintf('Log-likelihood: %.2f\n', model.log_likelihood);
fprintf('Log-prior: %.2f\n', model.log_prior_theta);

fprintf('\nVelocity monotonicity check:\n');
vs = model.theta(6:11);
fprintf('Vs: ');
fprintf('%.2f ', vs);
fprintf('\n');
fprintf('Differences: ');
fprintf('%.3f ', diff(vs));
fprintf('\n');
if all(diff(vs) >= 0)
    fprintf('Monotonicity: PASSED\n');
else
    fprintf('Monotonicity: FAILED\n');
end

% Visualization
if prior.use_hierarchical
    figure('Position', [100, 100, 1000, 400]);
    mode_str = 'Hierarchical Bayesian';
else
    figure('Position', [100, 100, 500, 400]);
    mode_str = 'Simple MCMC (Uniform)';
end

% Plot 1: Initialized velocity profile
if prior.use_hierarchical
    subplot(1,2,1);
else
    subplot(1,1,1);
end

h_vals = model.theta(1:5);
vs_vals = model.theta(6:11);
depths = [0; cumsum(h_vals)];
max_depth = sum(h_vals) + 10;

hold on;
for i = 1:6
    if i <= 5
        fill([vs_vals(i)-0.1 vs_vals(i)+0.1 vs_vals(i)+0.1 vs_vals(i)-0.1], ...
             [depths(i) depths(i) depths(i+1) depths(i+1)], 'b', 'FaceAlpha', 0.3);
        plot([vs_vals(i) vs_vals(i)], [depths(i) depths(i+1)], 'b-', 'LineWidth', 2);
        if i < 6
            plot([vs_vals(i) vs_vals(i+1)], [depths(i+1) depths(i+1)], 'b-', 'LineWidth', 2);
        end
    else
        fill([vs_vals(6)-0.1 vs_vals(6)+0.1 vs_vals(6)+0.1 vs_vals(6)-0.1], ...
             [depths(6) depths(6) max_depth max_depth], 'b', 'FaceAlpha', 0.3);
        plot([vs_vals(6) vs_vals(6)], [depths(6) max_depth], 'b-', 'LineWidth', 2);
    end
end
set(gca, 'YDir', 'reverse');
xlabel('Vs (km/s)');
ylabel('Depth (km)');
title('Initialized Velocity Profile');
grid on;
xlim([0 5]);
hold off;

% Plot 2: Sigma_theta covariance matrix (only for hierarchical mode)
if prior.use_hierarchical
    subplot(1,2,2);
    imagesc(model.Sigma_theta);
    colorbar;
    set(gca, 'XTick', 1:11, 'XTickLabel', prior.param_names);
    set(gca, 'YTick', 1:11, 'YTickLabel', prior.param_names);
    xtickangle(45);
    title('Initial Sigma\_theta (Covariance Matrix)');
    axis square;
end

sgtitle(sprintf('c2\\_initialize\\_hbi\\_model [%s]', mode_str));

fprintf('\nTest complete.\n');