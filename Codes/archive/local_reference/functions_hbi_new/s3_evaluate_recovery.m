function report = s3_evaluate_recovery(results)

fprintf('S3: Recovery Evaluation\n\n');

prior = results.prior;
true_model = results.true_model;
theta_true = true_model.theta(:);
n_params = prior.n_params;

report = struct();
report.prior = prior;
report.true_model = true_model;

report.theta_true   = theta_true;
report.theta_mean   = results.theta_mean;
report.theta_median = results.theta_median;
report.theta_std    = results.theta_std;
report.theta_q05    = results.theta_q05;
report.theta_q95    = results.theta_q95;
report.theta_map    = results.theta_map;

report.bias = results.theta_mean - theta_true;
report.rel_bias = report.bias ./ abs(theta_true);

ci_width = results.theta_q95 - results.theta_q05;
report.ci_width = ci_width;

in_ci = (theta_true >= results.theta_q05) & (theta_true <= results.theta_q95);
report.in_90ci = in_ci;
report.coverage = sum(in_ci) / n_params;

range = prior.bounds.upper - prior.bounds.lower;
report.nrmse = sqrt(mean(((results.theta_mean - theta_true) ./ range).^2));

report.Rhat = results.Rhat;
report.n_converged = sum(results.Rhat < 1.1);

print_parameter_table(report, prior);
print_summary(report, prior);
plot_recovery(results, report, prior);

fprintf('\nS3 complete.\n');

end


function print_parameter_table(report, prior)

fprintf('Parameter Recovery:\n');
fprintf('%-6s  %8s  %8s  %8s  %8s  %10s  %5s  %5s\n', ...
    'Param', 'True', 'Mean', 'Std', 'MAP', '90%CI', 'InCI', 'Rhat');

for i = 1:prior.n_params
    ci_str = sprintf('[%.3f,%.3f]', report.theta_q05(i), report.theta_q95(i));
    if report.in_90ci(i)
        flag = 'yes';
    else
        flag = 'NO';
    end
    fprintf('%-6s  %8.4f  %8.4f  %8.4f  %8.4f  %10s  %5s  %5.3f\n', ...
        prior.param_names{i}, report.theta_true(i), report.theta_mean(i), ...
        report.theta_std(i), report.theta_map(i), ci_str, flag, report.Rhat(i));
end

end


function print_summary(report, prior)

fprintf('\nRecovery Summary:\n');
fprintf('  Coverage (true in 90%% CI): %.0f%% (%d/%d)\n', ...
    report.coverage*100, sum(report.in_90ci), prior.n_params);
fprintf('  Normalized RMSE: %.4f\n', report.nrmse);
fprintf('  Converged (Rhat<1.1): %d/%d\n', report.n_converged, prior.n_params);

h_idx = prior.idx.h;
vs_idx = prior.idx.vs;
fprintf('  Thickness bias (mean): %.4f km\n', mean(abs(report.bias(h_idx))));
fprintf('  Velocity bias (mean):  %.4f km/s\n', mean(abs(report.bias(vs_idx))));

fprintf('  Thickness coverage: %.0f%%\n', 100*mean(report.in_90ci(h_idx)));
fprintf('  Velocity coverage:  %.0f%%\n', 100*mean(report.in_90ci(vs_idx)));

end


function plot_recovery(results, report, prior)

fig = figure('Position', [50, 50, 1600, 1000], 'Visible', 'off');

subplot(2, 3, 1);
theta_true = report.theta_true;
h_true = theta_true(prior.idx.h);
vs_true = theta_true(prior.idx.vs);
z_true = [0; cumsum(h_true)];
for i = 1:length(vs_true)
    zt = z_true(i);
    if i < length(vs_true), zb = z_true(i+1); else, zb = z_true(end) + 5; end
    plot([vs_true(i), vs_true(i)], [zt, zb], 'r-', 'LineWidth', 2.5); hold on;
    if i < length(vs_true), plot([vs_true(i), vs_true(i+1)], [zb, zb], 'r-', 'LineWidth', 2.5); end
end

n_draw = min(200, size(results.all_theta, 1));
idx_draw = randperm(size(results.all_theta, 1), n_draw);
for k = 1:n_draw
    th = results.all_theta(idx_draw(k), :)';
    h_k = th(prior.idx.h);
    vs_k = th(prior.idx.vs);
    z_k = [0; cumsum(h_k)];
    for i = 1:length(vs_k)
        zt = z_k(i);
        if i < length(vs_k), zb = z_k(i+1); else, zb = z_k(end) + 5; end
        plot([vs_k(i), vs_k(i)], [zt, zb], 'Color', [0.6 0.6 0.9 0.15], 'LineWidth', 0.5);
        if i < length(vs_k), plot([vs_k(i), vs_k(i+1)], [zb, zb], 'Color', [0.6 0.6 0.9 0.15], 'LineWidth', 0.5); end
    end
end

h_mean = report.theta_mean(prior.idx.h);
vs_mean = report.theta_mean(prior.idx.vs);
z_mean = [0; cumsum(h_mean)];
for i = 1:length(vs_mean)
    zt = z_mean(i);
    if i < length(vs_mean), zb = z_mean(i+1); else, zb = z_mean(end) + 5; end
    plot([vs_mean(i), vs_mean(i)], [zt, zb], 'b-', 'LineWidth', 2);
    if i < length(vs_mean), plot([vs_mean(i), vs_mean(i+1)], [zb, zb], 'b-', 'LineWidth', 2); end
end

set(gca, 'YDir', 'reverse');
xlabel('Vs (km/s)'); ylabel('Depth (km)');
title('Velocity Profile Recovery');
xlim([0 5]); grid on;
legend('True', 'Location', 'southwest');

subplot(2, 3, 2);
n_vs = length(prior.idx.vs);
x_pos = 1:n_vs;
errorbar(x_pos, report.theta_mean(prior.idx.vs), ...
    report.theta_mean(prior.idx.vs) - report.theta_q05(prior.idx.vs), ...
    report.theta_q95(prior.idx.vs) - report.theta_mean(prior.idx.vs), ...
    'bo', 'MarkerSize', 8, 'LineWidth', 1.5);
hold on;
plot(x_pos, theta_true(prior.idx.vs), 'r^', 'MarkerSize', 10, 'LineWidth', 2);
set(gca, 'XTick', x_pos, 'XTickLabel', prior.param_names(prior.idx.vs));
xtickangle(45);
ylabel('Vs (km/s)'); title('Velocity Recovery');
legend('Mean +/- 90%CI', 'True', 'Location', 'northwest');
grid on;

subplot(2, 3, 3);
n_h = length(prior.idx.h);
x_pos = 1:n_h;
errorbar(x_pos, report.theta_mean(prior.idx.h), ...
    report.theta_mean(prior.idx.h) - report.theta_q05(prior.idx.h), ...
    report.theta_q95(prior.idx.h) - report.theta_mean(prior.idx.h), ...
    'bo', 'MarkerSize', 8, 'LineWidth', 1.5);
hold on;
plot(x_pos, theta_true(prior.idx.h), 'r^', 'MarkerSize', 10, 'LineWidth', 2);
set(gca, 'XTick', x_pos, 'XTickLabel', prior.param_names(prior.idx.h));
xtickangle(45);
ylabel('Thickness (km)'); title('Thickness Recovery');
legend('Mean +/- 90%CI', 'True', 'Location', 'northwest');
grid on;

subplot(2, 3, 4);
plot(results.all_logL, 'k-', 'LineWidth', 0.5);
xlabel('Sample index'); ylabel('Log-likelihood');
title('Log-likelihood Trace');
grid on;

subplot(2, 3, 5);
bar_data = [report.Rhat, ones(prior.n_params, 1) * 1.1];
b = bar(bar_data(:,1));
hold on;
yline(1.1, 'r--', 'LineWidth', 1.5);
set(gca, 'XTick', 1:prior.n_params, 'XTickLabel', prior.param_names);
xtickangle(45);
ylabel('Rhat'); title('Convergence Diagnostics');
grid on;

subplot(2, 3, 6);
coverage_str = sprintf('Coverage: %.0f%% (%d/%d)', report.coverage*100, sum(report.in_90ci), prior.n_params);
nrmse_str = sprintf('NRMSE: %.4f', report.nrmse);
conv_str = sprintf('Converged: %d/%d', report.n_converged, prior.n_params);
h_bias_str = sprintf('Mean |h bias|: %.4f km', mean(abs(report.bias(prior.idx.h))));
vs_bias_str = sprintf('Mean |Vs bias|: %.4f km/s', mean(abs(report.bias(prior.idx.vs))));
time_str = sprintf('Elapsed: %s', results.elapsed_str);
chains_str = sprintf('Chains: %d, Samples: %d', results.n_chains, results.n_total);

info = sprintf('%s\n%s\n%s\n%s\n%s\n%s\n%s\nCase: %s\nNoise: %s', ...
    coverage_str, nrmse_str, conv_str, h_bias_str, vs_bias_str, ...
    time_str, chains_str, results.true_model.case_name, results.true_model.noise_type);
text(0.1, 0.9, info, 'VerticalAlignment', 'top', 'FontSize', 10, 'FontName', 'FixedWidth', 'Units', 'normalized');
axis off; title('Summary');

sgtitle(sprintf('Recovery: %s (%s noise)', results.true_model.case_name, results.true_model.noise_type), ...
    'FontSize', 14, 'FontWeight', 'bold');

filename = sprintf('s3_recovery_%s_%s.png', results.true_model.case_name, results.true_model.noise_type);
saveas(fig, filename);
fprintf('\nFigure saved: %s\n', filename);
close(fig);

end
