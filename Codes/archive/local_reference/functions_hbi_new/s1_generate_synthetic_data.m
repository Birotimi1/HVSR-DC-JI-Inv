function [syn_data, true_model] = s1_generate_synthetic_data(case_name, noise_type, noise_params)

if nargin < 1 || isempty(case_name), case_name = 'moderate_sed'; end
if nargin < 2 || isempty(noise_type), noise_type = 'independent'; end
if nargin < 3 || isempty(noise_params), noise_params = get_default_noise_params(); end

fprintf('S1: Synthetic Data Generator\n');
fprintf('Case: %s\n', case_name);
fprintf('Noise type: %s\n\n', noise_type);

prior = c1_define_hbi_prior();
setup_paths(prior);

true_model = create_true_model(case_name, prior);
print_true_model(true_model, prior);

[syn_data, true_model] = compute_clean_synthetics(true_model, prior);

syn_data = add_noise(syn_data, true_model, noise_type, noise_params);

true_model.noise_type = noise_type;
true_model.noise_params = noise_params;
true_model.prior = prior;

print_data_summary(syn_data);
plot_synthetic_data(syn_data, true_model, prior);

fprintf('\nS1 complete.\n');

end


function setup_paths(prior)

bin_path = prior.paths.cps_bin;
setenv('PATH', [bin_path, ':/usr/bin:/bin:/usr/sbin:/sbin']);

fwd_path = fullfile(prior.paths.base, 'Codes', 'Mod1_forward_models');
func_path = fullfile(prior.paths.base, 'AGU_models', 'functions');
codes_func = fullfile(prior.paths.base, 'Codes', 'functions');
hbi_path = fullfile(prior.paths.base, 'Codes', 'Mod5_HBI', 'functions_hbi_new');

if ~contains(path, fwd_path), addpath(fwd_path); end
if ~contains(path, func_path), addpath(func_path); end
if ~contains(path, codes_func), addpath(codes_func); end
if ~contains(path, hbi_path), addpath(hbi_path); end

fprintf('Paths configured.\n');

end


function noise_params = get_default_noise_params()

noise_params.hvsr_rel  = 0.05;
noise_params.ellip_rel = 0.05;
noise_params.cph_abs   = 0.03;
noise_params.ugr_abs   = 0.05;

noise_params.corr_length_hvsr  = 0.15;
noise_params.corr_length_ellip = 0.15;
noise_params.corr_length_cph   = 0.10;
noise_params.corr_length_ugr   = 0.12;

noise_params.outlier_fraction = 0.05;
noise_params.outlier_scale    = 5;

end


function true_model = create_true_model(case_name, prior)

switch lower(case_name)
    case 'thin_sed',      true_model = create_thin_sediment_model();
    case 'moderate_sed',   true_model = create_moderate_sediment_model();
    case 'thick_sed',      true_model = create_thick_sediment_model();
    otherwise, error('Unknown case: %s', case_name);
end

true_model.case_name = case_name;
validate_true_model(true_model, prior);

end


function true_model = create_thin_sediment_model()

h  = [0.015; 0.040; 0.20; 0.75; 3.5; 7.0; 12.0; 14.0; 18.0];
vs = [0.22; 0.42; 0.75; 1.60; 3.25; 3.50; 3.70; 3.90; 4.25; 4.50];

true_model.theta       = [h; vs];
true_model.description = 'Thin sediments over crystalline basement';
true_model.sed_thickness = sum(h(1:4));
true_model.moho_depth    = sum(h(1:7));
true_model.total_depth   = sum(h);

end


function true_model = create_moderate_sediment_model()

h  = [0.025; 0.08; 0.45; 2.00; 5.0; 9.0; 13.0; 15.0; 19.0];
vs = [0.20; 0.38; 0.68; 1.35; 2.90; 3.45; 3.65; 3.85; 4.20; 4.45];

true_model.theta       = [h; vs];
true_model.description = 'Moderate sediments';
true_model.sed_thickness = sum(h(1:4));
true_model.moho_depth    = sum(h(1:7));
true_model.total_depth   = sum(h);

end


function true_model = create_thick_sediment_model()

h  = [0.035; 0.12; 0.70; 3.00; 7.5; 10.0; 14.0; 16.0; 20.0];
vs = [0.18; 0.32; 0.55; 1.10; 2.10; 3.15; 3.50; 3.75; 4.15; 4.40];

true_model.theta       = [h; vs];
true_model.description = 'Thick sediments (deep basin)';
true_model.sed_thickness = sum(h(1:5));
true_model.moho_depth    = sum(h(1:8));
true_model.total_depth   = sum(h);

end


function validate_true_model(true_model, prior)

theta = true_model.theta;
lb = prior.bounds.lower;
ub = prior.bounds.upper;

if length(theta) ~= prior.n_params
    error('True model has %d parameters, expected %d', length(theta), prior.n_params);
end

for i = 1:length(theta)
    if theta(i) < lb(i) || theta(i) > ub(i)
        error('Parameter %s = %.4f outside bounds [%.4f, %.4f]', ...
            prior.param_names{i}, theta(i), lb(i), ub(i));
    end
end

vs = theta(prior.idx.vs);
for i = 1:(length(vs)-1)
    if vs(i+1) < vs(i)
        error('Vs monotonicity violated: Vs(%d)=%.3f > Vs(%d)=%.3f', i, vs(i), i+1, vs(i+1));
    end
end

fprintf('True model validated: within bounds and monotonic.\n');

end


function print_true_model(true_model, prior)

theta = true_model.theta;
h  = theta(prior.idx.h);
vs = theta(prior.idx.vs);

fprintf('\nTrue Model: %s\n', true_model.description);
fprintf('Thickness (km):     ');
fprintf('%.3f  ', h);
fprintf('\n');
fprintf('Velocity (km/s):    ');
fprintf('%.2f  ', vs);
fprintf('\n');
fprintf('Sediment thickness: %.2f km\n', true_model.sed_thickness);
fprintf('Moho depth:         %.2f km\n', true_model.moho_depth);
fprintf('Total depth:        %.2f km\n\n', true_model.total_depth);

end


function [syn_data, true_model] = compute_clean_synthetics(true_model, prior)

theta = true_model.theta;
h  = theta(prior.idx.h);
vs = theta(prior.idx.vs);
model_matrix = build_model_matrix(h, vs);
true_model.model_matrix = model_matrix;

syn_data = struct();
true_model.clean = struct();

syn_data.hvsr.f    = logspace(log10(0.2), log10(25), 80)';
syn_data.hvsr.obs  = ones(80, 1);
syn_data.hvsr.sig  = ones(80, 1);

syn_data.ellip.T   = linspace(3, 25, 50)';
syn_data.ellip.obs = ones(50, 1);
syn_data.ellip.sig = ones(50, 1);

syn_data.cph.T     = linspace(9, 35, 35)';
syn_data.cph.obs   = ones(35, 1);
syn_data.cph.sig   = ones(35, 1);

syn_data.ugr.T     = linspace(3, 25, 40)';
syn_data.ugr.obs   = ones(40, 1);
syn_data.ugr.sig   = ones(40, 1);

config = build_forward_config(syn_data);
fwd_data = build_forward_data(syn_data);

fprintf('Computing forward predictions for all data types...\n');
pred = forward_model(model_matrix, fwd_data, config);

if pred.hvsr.status == 0 && ~isempty(pred.hvsr.val)
    true_model.clean.hvsr = pred.hvsr.val(:);
    fprintf('  HVSR computed: %d points\n', length(true_model.clean.hvsr));
else
    error('HVSR forward model failed (status=%d)', pred.hvsr.status);
end

if pred.ellip.status == 0 && ~isempty(pred.ellip.val)
    true_model.clean.ellip = pred.ellip.val(:);
    fprintf('  Ellipticity computed: %d points\n', length(true_model.clean.ellip));
else
    error('Ellipticity forward model failed (status=%d)', pred.ellip.status);
end

if pred.cph.status == 0 && ~isempty(pred.cph.val)
    true_model.clean.cph = pred.cph.val(:);
    fprintf('  Phase velocity computed: %d points\n', length(true_model.clean.cph));
else
    error('Phase velocity forward model failed (status=%d)', pred.cph.status);
end

if pred.ugr.status == 0 && ~isempty(pred.ugr.val)
    true_model.clean.ugr = pred.ugr.val(:);
    fprintf('  Group velocity computed: %d points\n', length(true_model.clean.ugr));
else
    error('Group velocity forward model failed (status=%d)', pred.ugr.status);
end

fprintf('  All forward models succeeded.\n');

end


function config = build_forward_config(data)

config.use_hvsr  = isfield(data, 'hvsr')  && isfield(data.hvsr,  'f') && ~isempty(data.hvsr.f);
config.use_ellip = isfield(data, 'ellip') && isfield(data.ellip, 'T') && ~isempty(data.ellip.T);
config.use_cph   = isfield(data, 'cph')   && isfield(data.cph,   'T') && ~isempty(data.cph.T);
config.use_ugr   = isfield(data, 'ugr')   && isfield(data.ugr,   'T') && ~isempty(data.ugr.T);

config.hvsr.nf   = 100;
config.hvsr.fmin = 0.1;
config.hvsr.fmax = 30;
config.hvsr.nmr  = 10;
config.hvsr.nml  = 10;
config.hvsr.nks  = 1000;

config.ellip.nf  = 100;
config.disp.nmode = 0;

end


function fwd_data = build_forward_data(data)

fwd_data = struct();

if isfield(data, 'hvsr') && isfield(data.hvsr, 'f') && ~isempty(data.hvsr.f)
    fwd_data.hvsr.f   = data.hvsr.f(:);
    fwd_data.hvsr.obs = data.hvsr.obs(:);
    fwd_data.hvsr.sig = data.hvsr.sig(:);
end

if isfield(data, 'ellip') && isfield(data.ellip, 'T') && ~isempty(data.ellip.T)
    fwd_data.ellip.T   = data.ellip.T(:);
    fwd_data.ellip.obs = data.ellip.obs(:);
    fwd_data.ellip.sig = data.ellip.sig(:);
end

if isfield(data, 'cph') && isfield(data.cph, 'T') && ~isempty(data.cph.T)
    fwd_data.cph.T   = data.cph.T(:);
    fwd_data.cph.obs = data.cph.obs(:);
    fwd_data.cph.sig = data.cph.sig(:);
end

if isfield(data, 'ugr') && isfield(data.ugr, 'T') && ~isempty(data.ugr.T)
    fwd_data.ugr.T   = data.ugr.T(:);
    fwd_data.ugr.obs = data.ugr.obs(:);
    fwd_data.ugr.sig = data.ugr.sig(:);
end

end


function model_matrix = build_model_matrix(h, vs)

n = numel(vs);
model_matrix = zeros(n, 4);

for i = 1:n
    if i <= numel(h)
        model_matrix(i, 1) = h(i);
    else
        model_matrix(i, 1) = 0;
    end
    model_matrix(i, 3) = vs(i);

    vp  = 0.9409 + 2.0947*vs(i) - 0.8206*vs(i)^2 + 0.2683*vs(i)^3 - 0.0251*vs(i)^4;
    rho = 1.6612*vp - 0.4721*vp^2 + 0.0671*vp^3 - 0.0043*vp^4 + 0.000106*vp^5;
    vp  = max(vp, vs(i) * 1.5);
    rho = max(rho, 1.5);

    model_matrix(i, 2) = vp;
    model_matrix(i, 4) = rho;
end

end


function syn_data = add_noise(syn_data, true_model, noise_type, noise_params)

fprintf('\nAdding %s noise...\n', noise_type);

switch lower(noise_type)
    case 'independent',          syn_data = add_independent_noise(syn_data, true_model, noise_params);
    case 'correlated',           syn_data = add_correlated_noise(syn_data, true_model, noise_params);
    case 'correlated_outliers',  syn_data = add_correlated_noise_with_outliers(syn_data, true_model, noise_params);
    otherwise, error('Unknown noise type: %s', noise_type);
end

end


function syn_data = add_independent_noise(syn_data, true_model, p)

n = length(true_model.clean.hvsr);
syn_data.hvsr.obs = true_model.clean.hvsr .* (1 + p.hvsr_rel * randn(n, 1));
syn_data.hvsr.obs(syn_data.hvsr.obs < 0.1) = 0.1;
syn_data.hvsr.sig = p.hvsr_rel * abs(true_model.clean.hvsr);
syn_data.hvsr.sig(syn_data.hvsr.sig < 0.05) = 0.05;
fprintf('  HVSR: multiplicative noise, sigma_rel = %.1f%%\n', p.hvsr_rel*100);

n = length(true_model.clean.ellip);
syn_data.ellip.obs = true_model.clean.ellip .* (1 + p.ellip_rel * randn(n, 1));
syn_data.ellip.obs(syn_data.ellip.obs < 0.1) = 0.1;
syn_data.ellip.sig = p.ellip_rel * abs(true_model.clean.ellip);
syn_data.ellip.sig(syn_data.ellip.sig < 0.02) = 0.02;
fprintf('  Ellipticity: multiplicative noise, sigma_rel = %.1f%%\n', p.ellip_rel*100);

n = length(true_model.clean.cph);
syn_data.cph.obs = true_model.clean.cph + p.cph_abs * randn(n, 1);
syn_data.cph.sig = p.cph_abs * ones(n, 1);
fprintf('  Phase velocity: additive noise, sigma = %.3f km/s\n', p.cph_abs);

n = length(true_model.clean.ugr);
syn_data.ugr.obs = true_model.clean.ugr + p.ugr_abs * randn(n, 1);
syn_data.ugr.sig = p.ugr_abs * ones(n, 1);
fprintf('  Group velocity: additive noise, sigma = %.3f km/s\n', p.ugr_abs);

end


function syn_data = add_correlated_noise(syn_data, true_model, p)

corr = generate_correlated_noise(log10(syn_data.hvsr.f), p.corr_length_hvsr) * p.hvsr_rel;
syn_data.hvsr.obs = true_model.clean.hvsr .* (1 + corr);
syn_data.hvsr.obs(syn_data.hvsr.obs < 0.1) = 0.1;
syn_data.hvsr.sig = p.hvsr_rel * abs(true_model.clean.hvsr);
syn_data.hvsr.sig(syn_data.hvsr.sig < 0.05) = 0.05;
fprintf('  HVSR: correlated noise, sigma_rel = %.1f%%, corr_length = %.2f decades\n', p.hvsr_rel*100, p.corr_length_hvsr);

corr = generate_correlated_noise(log10(syn_data.ellip.T), p.corr_length_ellip) * p.ellip_rel;
syn_data.ellip.obs = true_model.clean.ellip .* (1 + corr);
syn_data.ellip.obs(syn_data.ellip.obs < 0.1) = 0.1;
syn_data.ellip.sig = p.ellip_rel * abs(true_model.clean.ellip);
syn_data.ellip.sig(syn_data.ellip.sig < 0.02) = 0.02;
fprintf('  Ellipticity: correlated noise, sigma_rel = %.1f%%, corr_length = %.2f decades\n', p.ellip_rel*100, p.corr_length_ellip);

n = length(true_model.clean.cph);
corr = generate_correlated_noise(log10(syn_data.cph.T), p.corr_length_cph) * p.cph_abs;
syn_data.cph.obs = true_model.clean.cph + corr;
syn_data.cph.sig = p.cph_abs * ones(n, 1);
fprintf('  Phase velocity: correlated noise, sigma = %.3f km/s, corr_length = %.2f decades\n', p.cph_abs, p.corr_length_cph);

n = length(true_model.clean.ugr);
corr = generate_correlated_noise(log10(syn_data.ugr.T), p.corr_length_ugr) * p.ugr_abs;
syn_data.ugr.obs = true_model.clean.ugr + corr;
syn_data.ugr.sig = p.ugr_abs * ones(n, 1);
fprintf('  Group velocity: correlated noise, sigma = %.3f km/s, corr_length = %.2f decades\n', p.ugr_abs, p.corr_length_ugr);

end


function syn_data = add_correlated_noise_with_outliers(syn_data, true_model, p)

syn_data = add_correlated_noise(syn_data, true_model, p);

frac = p.outlier_fraction;
k    = p.outlier_scale;
fprintf('\nAdding outliers (%.1f%% at %.1fx scale)...\n', frac*100, k);

mask = rand(length(syn_data.hvsr.obs), 1) < frac;
if any(mask)
    syn_data.hvsr.obs(mask) = syn_data.hvsr.obs(mask) .* (1 + (k-1)*p.hvsr_rel*randn(sum(mask),1));
    syn_data.hvsr.obs(syn_data.hvsr.obs < 0.1) = 0.1;
end
fprintf('  HVSR: %d outliers\n', sum(mask));

mask = rand(length(syn_data.ellip.obs), 1) < frac;
if any(mask)
    syn_data.ellip.obs(mask) = syn_data.ellip.obs(mask) .* (1 + (k-1)*p.ellip_rel*randn(sum(mask),1));
    syn_data.ellip.obs(syn_data.ellip.obs < 0.1) = 0.1;
end
fprintf('  Ellipticity: %d outliers\n', sum(mask));

mask = rand(length(syn_data.cph.obs), 1) < frac;
if any(mask)
    syn_data.cph.obs(mask) = syn_data.cph.obs(mask) + (k-1)*p.cph_abs*randn(sum(mask),1);
end
fprintf('  Phase velocity: %d outliers\n', sum(mask));

mask = rand(length(syn_data.ugr.obs), 1) < frac;
if any(mask)
    syn_data.ugr.obs(mask) = syn_data.ugr.obs(mask) + (k-1)*p.ugr_abs*randn(sum(mask),1);
end
fprintf('  Group velocity: %d outliers\n', sum(mask));

end


function corr_noise = generate_correlated_noise(x, corr_length)

n = length(x);
white = randn(n, 1);
dx = mean(diff(x));

if dx == 0
    corr_noise = white;
    return;
end

sigma_k = corr_length / abs(dx);
if sigma_k < 0.5
    corr_noise = white;
    return;
end

kw = ceil(3 * sigma_k);
kx = (-kw:kw)';
kernel = exp(-0.5 * (kx / sigma_k).^2);
kernel = kernel / sum(kernel);

padded = [white(1)*ones(kw,1); white; white(end)*ones(kw,1)];
smoothed = conv(padded, kernel, 'same');
corr_noise = smoothed(kw+1:end-kw);

s = std(corr_noise);
if s > 0, corr_noise = corr_noise / s; end

end


function print_data_summary(syn_data)

fprintf('\nSynthetic Data Summary:\n');
fprintf('  HVSR:         %d points, f = %.2f - %.2f Hz\n', length(syn_data.hvsr.f), min(syn_data.hvsr.f), max(syn_data.hvsr.f));
fprintf('  Ellipticity:  %d points, T = %.1f - %.1f s\n', length(syn_data.ellip.T), min(syn_data.ellip.T), max(syn_data.ellip.T));
fprintf('  Phase vel:    %d points, T = %.1f - %.1f s\n', length(syn_data.cph.T), min(syn_data.cph.T), max(syn_data.cph.T));
fprintf('  Group vel:    %d points, T = %.1f - %.1f s\n', length(syn_data.ugr.T), min(syn_data.ugr.T), max(syn_data.ugr.T));

end


function plot_synthetic_data(syn_data, true_model, prior)

fig = figure('Position', [100, 100, 1400, 800], 'Visible', 'off');

subplot(2, 3, 1);
semilogx(syn_data.hvsr.f, true_model.clean.hvsr, 'b-', 'LineWidth', 2);
hold on;
errorbar(syn_data.hvsr.f, syn_data.hvsr.obs, syn_data.hvsr.sig, 'k.', 'MarkerSize', 8, 'CapSize', 0);
xlabel('Frequency (Hz)'); ylabel('HVSR Amplitude'); title('HVSR');
legend('Clean', 'Noisy', 'Location', 'best'); xlim([0.1 30]); grid on;

subplot(2, 3, 2);
plot(syn_data.ellip.T, true_model.clean.ellip, 'b-', 'LineWidth', 2);
hold on;
errorbar(syn_data.ellip.T, syn_data.ellip.obs, syn_data.ellip.sig, 'k.', 'MarkerSize', 8, 'CapSize', 0);
xlabel('Period (s)'); ylabel('Ellipticity'); title('Rayleigh Wave Ellipticity');
legend('Clean', 'Noisy', 'Location', 'best'); grid on;

subplot(2, 3, 4);
plot(syn_data.cph.T, true_model.clean.cph, 'b-', 'LineWidth', 2);
hold on;
errorbar(syn_data.cph.T, syn_data.cph.obs, syn_data.cph.sig, 'k.', 'MarkerSize', 8, 'CapSize', 0);
xlabel('Period (s)'); ylabel('Phase Velocity (km/s)'); title('Phase Velocity');
legend('Clean', 'Noisy', 'Location', 'best'); grid on;

subplot(2, 3, 5);
plot(syn_data.ugr.T, true_model.clean.ugr, 'b-', 'LineWidth', 2);
hold on;
errorbar(syn_data.ugr.T, syn_data.ugr.obs, syn_data.ugr.sig, 'k.', 'MarkerSize', 8, 'CapSize', 0);
xlabel('Period (s)'); ylabel('Group Velocity (km/s)'); title('Group Velocity');
legend('Clean', 'Noisy', 'Location', 'best'); grid on;

subplot(2, 3, 3);
theta = true_model.theta;
h  = theta(prior.idx.h);
vs = theta(prior.idx.vs);
z = [0; cumsum(h)];
for i = 1:length(vs)
    zt = z(i);
    if i < length(vs), zb = z(i+1); else, zb = z(end) + 5; end
    plot([vs(i), vs(i)], [zt, zb], 'b-', 'LineWidth', 2); hold on;
    if i < length(vs), plot([vs(i), vs(i+1)], [zb, zb], 'b-', 'LineWidth', 2); end
end
set(gca, 'YDir', 'reverse');
xlabel('Vs (km/s)'); ylabel('Depth (km)'); title('True Velocity Model');
xlim([0 5]); ylim([0 min(80, true_model.total_depth + 10)]); grid on;

subplot(2, 3, 6);
info_str = sprintf(['Case: %s\n' ...
    'Description: %s\n\n' ...
    'Sediment thickness: %.2f km\n' ...
    'Moho depth: %.2f km\n' ...
    'Total depth: %.2f km\n\n' ...
    'Noise type: %s\n' ...
    'HVSR noise: %.1f%% (rel)\n' ...
    'Ellip noise: %.1f%% (rel)\n' ...
    'Cph noise: %.3f km/s\n' ...
    'Ugr noise: %.3f km/s'], ...
    true_model.case_name, true_model.description, ...
    true_model.sed_thickness, true_model.moho_depth, true_model.total_depth, ...
    true_model.noise_type, ...
    true_model.noise_params.hvsr_rel*100, true_model.noise_params.ellip_rel*100, ...
    true_model.noise_params.cph_abs, true_model.noise_params.ugr_abs);
text(0.1, 0.9, info_str, 'VerticalAlignment', 'top', 'FontSize', 9, 'FontName', 'FixedWidth', 'Units', 'normalized');
axis off; title('Model Information');

sgtitle(sprintf('Synthetic Data: %s', true_model.description), 'FontSize', 14, 'FontWeight', 'bold');

filename = sprintf('s1_synthetic_data_%s_%s.png', true_model.case_name, true_model.noise_type);
saveas(fig, filename);
fprintf('\nFigure saved: %s\n', filename);
close(fig);

end
