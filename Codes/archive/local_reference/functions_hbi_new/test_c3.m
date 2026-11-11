% Test script for c3_compute_likelihood
clear; clc;

% Add paths to forward modeling codes
base_path = '/Users/birotimi/Library/CloudStorage/OneDrive-SyracuseUniversity/Desktop/PHD/HVSR-project/HVSR-Joint-Inversion/Codes';
addpath(genpath(base_path));

% Load prior and initialize model
prior = c1_define_hbi_prior();
model = c2_initialize_hbi_model(prior);

% Load station data
datapack_path = '/Users/birotimi/Library/CloudStorage/OneDrive-SyracuseUniversity/Desktop/PHD/HVSR-project/HVSR-Joint-Inversion/DATA/sta_datapack.mat';
fprintf('Loading station data from: %s\n', datapack_path);
load(datapack_path, 'sta');

% Find W21 station
sta_names = {sta.name};
idx_w21 = find(contains(sta_names, 'W21', 'IgnoreCase', true));

if isempty(idx_w21)
    fprintf('W21 not found. Available stations:\n');
    for i = 1:min(20, length(sta))
        fprintf('  %d: %s\n', i, sta(i).name);
    end
    error('Station W21 not found in datapack');
end

fprintf('Found W21 at index %d: %s\n\n', idx_w21(1), sta(idx_w21(1)).name);
data = sta(idx_w21(1));

% Display data summary
fprintf('Station W21 Data Summary:\n');
fprintf('  Location: (%.4f, %.4f)\n', data.lat, data.lon);

fprintf('\n  HVSR:\n');
if ~isempty(data.hvsr.f)
    fprintf('    Frequencies: %d points, [%.2f - %.2f] Hz\n', ...
        length(data.hvsr.f), min(data.hvsr.f), max(data.hvsr.f));
    fprintf('    Obs range: [%.2f - %.2f]\n', min(data.hvsr.obs), max(data.hvsr.obs));
else
    fprintf('    No HVSR data\n');
end

fprintf('\n  Ellipticity:\n');
if ~isempty(data.ellip.T)
    fprintf('    Periods: %d points, [%.2f - %.2f] s\n', ...
        length(data.ellip.T), min(data.ellip.T), max(data.ellip.T));
    fprintf('    Obs range: [%.2f - %.2f]\n', min(data.ellip.obs), max(data.ellip.obs));
else
    fprintf('    No ellipticity data\n');
end

fprintf('\n  Phase Velocity:\n');
if ~isempty(data.cph.T)
    valid_cph = ~isnan(data.cph.obs);
    fprintf('    Periods: %d points, [%.2f - %.2f] s\n', ...
        sum(valid_cph), min(data.cph.T(valid_cph)), max(data.cph.T(valid_cph)));
    fprintf('    Obs range: [%.2f - %.2f] km/s\n', ...
        min(data.cph.obs(valid_cph)), max(data.cph.obs(valid_cph)));
else
    fprintf('    No phase velocity data\n');
end

fprintf('\n  Group Velocity:\n');
if ~isempty(data.ugr.T)
    valid_ugr = ~isnan(data.ugr.obs);
    fprintf('    Periods: %d points, [%.2f - %.2f] s\n', ...
        sum(valid_ugr), min(data.ugr.T(valid_ugr)), max(data.ugr.T(valid_ugr)));
    fprintf('    Obs range: [%.2f - %.2f] km/s\n', ...
        min(data.ugr.obs(valid_ugr)), max(data.ugr.obs(valid_ugr)));
else
    fprintf('    No group velocity data\n');
end

% Test likelihood computation
fprintf('\nComputing likelihood with initial model...\n');
tic;
[log_L, log_L_components, pred] = c3_compute_likelihood(model.theta, model.sigma_e, data, prior);
elapsed = toc;

fprintf('\nResults:\n');
fprintf('  Total log-likelihood: %.4f\n', log_L);
fprintf('  Components:\n');
fprintf('    HVSR:        %.4f\n', log_L_components(1));
fprintf('    Ellipticity: %.4f\n', log_L_components(2));
fprintf('    Phase Vel:   %.4f\n', log_L_components(3));
fprintf('    Group Vel:   %.4f\n', log_L_components(4));
fprintf('  Computation time: %.2f s\n', elapsed);

% Visualization
figure('Position', [100, 100, 1200, 800]);

% Plot 1: HVSR
subplot(2,2,1);
if ~isempty(data.hvsr.f) && ~isempty(pred.hvsr)
    semilogx(data.hvsr.f, data.hvsr.obs, 'b-', 'LineWidth', 1.5); hold on;
    semilogx(data.hvsr.f, pred.hvsr, 'r--', 'LineWidth', 1.5);
    if ~isempty(data.hvsr.sig)
        fill([data.hvsr.f; flipud(data.hvsr.f)], ...
             [data.hvsr.obs + data.hvsr.sig; flipud(data.hvsr.obs - data.hvsr.sig)], ...
             'b', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    end
    xlabel('Frequency (Hz)');
    ylabel('HVSR Amplitude');
    legend('Observed', 'Predicted', 'Location', 'best');
    title(sprintf('HVSR (logL = %.1f)', log_L_components(1)));
    grid on;
else
    text(0.5, 0.5, 'No HVSR data', 'HorizontalAlignment', 'center');
    title('HVSR');
end

% Plot 2: Ellipticity
subplot(2,2,2);
if ~isempty(data.ellip.T) && ~isempty(pred.ellip)
    plot(data.ellip.T, data.ellip.obs, 'b-', 'LineWidth', 1.5); hold on;
    plot(data.ellip.T, pred.ellip, 'r--', 'LineWidth', 1.5);
    if ~isempty(data.ellip.sig)
        fill([data.ellip.T; flipud(data.ellip.T)], ...
             [data.ellip.obs + data.ellip.sig; flipud(data.ellip.obs - data.ellip.sig)], ...
             'b', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    end
    xlabel('Period (s)');
    ylabel('Ellipticity');
    legend('Observed', 'Predicted', 'Location', 'best');
    title(sprintf('Ellipticity (logL = %.1f)', log_L_components(2)));
    grid on;
else
    text(0.5, 0.5, 'No Ellipticity data', 'HorizontalAlignment', 'center');
    title('Ellipticity');
end

% Plot 3: Phase Velocity
subplot(2,2,3);
if ~isempty(data.cph.T) && ~isempty(pred.cph)
    valid = ~isnan(data.cph.obs) & ~isnan(pred.cph);
    plot(data.cph.T(valid), data.cph.obs(valid), 'b-', 'LineWidth', 1.5); hold on;
    plot(data.cph.T(valid), pred.cph(valid), 'r--', 'LineWidth', 1.5);
    xlabel('Period (s)');
    ylabel('Phase Velocity (km/s)');
    legend('Observed', 'Predicted', 'Location', 'best');
    title(sprintf('Phase Velocity (logL = %.1f)', log_L_components(3)));
    grid on;
else
    text(0.5, 0.5, 'No Phase Velocity data', 'HorizontalAlignment', 'center');
    title('Phase Velocity');
end

% Plot 4: Group Velocity
subplot(2,2,4);
if ~isempty(data.ugr.T) && ~isempty(pred.ugr)
    valid = ~isnan(data.ugr.obs) & ~isnan(pred.ugr);
    plot(data.ugr.T(valid), data.ugr.obs(valid), 'b-', 'LineWidth', 1.5); hold on;
    plot(data.ugr.T(valid), pred.ugr(valid), 'r--', 'LineWidth', 1.5);
    xlabel('Period (s)');
    ylabel('Group Velocity (km/s)');
    legend('Observed', 'Predicted', 'Location', 'best');
    title(sprintf('Group Velocity (logL = %.1f)', log_L_components(4)));
    grid on;
else
    text(0.5, 0.5, 'No Group Velocity data', 'HorizontalAlignment', 'center');
    title('Group Velocity');
end

sgtitle(sprintf('c3\\_compute\\_likelihood Test - Station %s', data.name));

fprintf('\nTest complete.\n');