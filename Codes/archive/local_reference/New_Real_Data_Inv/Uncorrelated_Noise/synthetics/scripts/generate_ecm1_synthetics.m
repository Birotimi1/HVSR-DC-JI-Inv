clear; clc; close all;

base = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion';
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new'));
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new', 'Functions'));
addpath(fullfile(base, 'Codes', 'Mod1_forward_models'));
addpath(fullfile(base, 'AGU_models', 'functions'));
addpath(fullfile(base, 'Codes', 'functions'));
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

synth_dir = fullfile(base, 'Codes', 'Mod5_HBI', 'New_Real_Data_Inv', ...
    'Uncorrelated_Noise', 'synthetics', 'data');
if ~exist(synth_dir, 'dir'), mkdir(synth_dir); end

ref_data = struct();
ref_data.hvsr.f = logspace(log10(0.2), log10(25), 80)';
ref_data.hvsr.obs = ones(80,1); ref_data.hvsr.sig = 0.1*ones(80,1);
ref_data.ellip.T = linspace(3, 25, 50)';
ref_data.ellip.obs = ones(50,1); ref_data.ellip.sig = 0.1*ones(50,1);
ref_data.cph.T = linspace(9, 35, 35)';
ref_data.cph.obs = 3*ones(35,1); ref_data.cph.sig = 0.03*ones(35,1);
ref_data.ugr.T = linspace(3, 25, 40)';
ref_data.ugr.obs = 3*ones(40,1); ref_data.ugr.sig = 0.05*ones(40,1);
prior = c1_define_hbi_prior(ref_data);

rng(42);

cases = define_ecm1_models(prior);

for ic = 1:length(cases)
    true_model = cases{ic};
    fprintf('\n=== %s ===\n', true_model.description);
    fprintf('Sed: %.2f km, Moho: %.1f km, Total: %.1f km\n', ...
        true_model.sed_thickness, true_model.moho_depth, true_model.total_depth);

    theta = true_model.theta;
    h  = theta(prior.idx.h);
    vs = theta(prior.idx.vs);
    fprintf('h  (km):   '); fprintf('%.3f ', h);  fprintf('\n');
    fprintf('Vs (km/s): '); fprintf('%.2f ', vs); fprintf('\n');

    model_matrix = build_model_matrix(h, vs);
    true_model.model_matrix = model_matrix;

    syn_data = struct();
    syn_data.hvsr.f    = logspace(log10(0.2), log10(25), 80)';
    syn_data.hvsr.obs  = ones(80,1);
    syn_data.hvsr.sig  = ones(80,1);
    syn_data.ellip.T   = linspace(3, 25, 50)';
    syn_data.ellip.obs = ones(50,1);
    syn_data.ellip.sig = ones(50,1);
    syn_data.cph.T     = linspace(9, 35, 35)';
    syn_data.cph.obs   = ones(35,1);
    syn_data.cph.sig   = ones(35,1);
    syn_data.ugr.T     = linspace(3, 25, 40)';
    syn_data.ugr.obs   = ones(40,1);
    syn_data.ugr.sig   = ones(40,1);

    config = build_forward_config(syn_data);
    fwd_data = build_forward_data(syn_data);

    fprintf('Computing forward predictions...\n');
    pred = forward_model(model_matrix, fwd_data, config);

    dtypes = {'hvsr','ellip','cph','ugr'};
    for d = 1:4
        dt = dtypes{d};
        if pred.(dt).status == 0 && ~isempty(pred.(dt).val)
            true_model.clean.(dt) = pred.(dt).val(:);
            fprintf('  %s: %d points\n', dt, length(true_model.clean.(dt)));
        else
            error('%s forward model failed (status=%d)', dt, pred.(dt).status);
        end
    end

    % Constant absolute noise for all 4 data types
    noise_params.hvsr_abs  = 0.10;
    noise_params.ellip_abs = 0.05;
    noise_params.cph_abs   = 0.03;
    noise_params.ugr_abs   = 0.05;

    % HVSR: filter NaN from forward model, then add constant noise
    clean_hvsr = true_model.clean.hvsr;
    valid_hvsr = ~isnan(clean_hvsr);
    syn_data.hvsr.f   = syn_data.hvsr.f(valid_hvsr);
    clean_hvsr = clean_hvsr(valid_hvsr);
    true_model.clean.hvsr = clean_hvsr;
    n = length(clean_hvsr);
    syn_data.hvsr.obs = clean_hvsr + noise_params.hvsr_abs * randn(n,1);
    syn_data.hvsr.obs(syn_data.hvsr.obs < 0.1) = 0.1;
    syn_data.hvsr.sig = noise_params.hvsr_abs * ones(n,1);

    % Ellipticity: filter NaN, then add constant noise
    clean_ellip = true_model.clean.ellip;
    valid_ellip = ~isnan(clean_ellip);
    syn_data.ellip.T  = syn_data.ellip.T(valid_ellip);
    clean_ellip = clean_ellip(valid_ellip);
    true_model.clean.ellip = clean_ellip;
    n = length(clean_ellip);
    syn_data.ellip.obs = clean_ellip + noise_params.ellip_abs * randn(n,1);
    syn_data.ellip.obs(syn_data.ellip.obs < 0.1) = 0.1;
    syn_data.ellip.sig = noise_params.ellip_abs * ones(n,1);

    % Phase velocity: constant noise (unchanged)
    n = length(true_model.clean.cph);
    syn_data.cph.obs = true_model.clean.cph + noise_params.cph_abs * randn(n,1);
    syn_data.cph.sig = noise_params.cph_abs * ones(n,1);

    % Group velocity: constant noise (unchanged)
    n = length(true_model.clean.ugr);
    syn_data.ugr.obs = true_model.clean.ugr + noise_params.ugr_abs * randn(n,1);
    syn_data.ugr.sig = noise_params.ugr_abs * ones(n,1);

    true_model.noise_type = 'independent';
    true_model.noise_params = noise_params;
    true_model.prior = prior;

    fprintf('Noise added: hvsr %.3f abs, ellip %.3f abs, cph %.3f abs, ugr %.3f abs\n', ...
        noise_params.hvsr_abs, noise_params.ellip_abs, noise_params.cph_abs, noise_params.ugr_abs);
    fprintf('Points after NaN filter: hvsr=%d, ellip=%d, cph=%d, ugr=%d\n', ...
        length(syn_data.hvsr.f), length(syn_data.ellip.T), length(syn_data.cph.T), length(syn_data.ugr.T));

    outfile = fullfile(synth_dir, sprintf('synth_%s.mat', true_model.case_name));
    save(outfile, 'syn_data', 'true_model', '-v7.3');
    fprintf('Saved: %s\n', outfile);

    plot_synthetic(syn_data, true_model, prior, synth_dir);
end

fprintf('\nAll 3 ECM1 synthetic datasets generated.\n');


function cases = define_ecm1_models(prior)

tm_thin = struct();
tm_thin.case_name = 'ecm1_thin';
tm_thin.description = 'ECM1 thin sediment (50m sed, 40km Moho)';
tm_thin.theta = [0.010; 0.040; 0.080; 0.870; 8.00; 14.0; 17.0; 8.00; 22.0; ...
                 0.20;  0.55;  1.50;  2.80;  3.55; 3.75; 3.98; 4.30; 4.45; 4.54];
tm_thin.sed_thickness = 0.05;
tm_thin.moho_depth = 40.0;
tm_thin.total_depth = 70.0;

tm_mod = struct();
tm_mod.case_name = 'ecm1_moderate';
tm_mod.description = 'ECM1 moderate sediment (2km sed, 33km Moho)';
tm_mod.theta = [0.020; 0.080; 0.400; 1.500; 6.00; 10.0; 15.0; 10.0; 27.0; ...
                0.22;  0.45;  0.95;  1.80;  3.40; 3.65; 3.95; 4.30; 4.45; 4.54];
tm_mod.sed_thickness = 2.0;
tm_mod.moho_depth = 33.0;
tm_mod.total_depth = 70.0;

tm_thick = struct();
tm_thick.case_name = 'ecm1_thick';
tm_thick.description = 'ECM1 thick sediment (5km sed, 32km Moho)';
tm_thick.theta = [0.030; 0.120; 0.850; 4.000; 5.00; 8.00; 14.0; 11.0; 27.0; ...
                  0.18;  0.40;  0.85;  1.40;  2.80; 3.55; 3.90; 4.30; 4.45; 4.54];
tm_thick.sed_thickness = 5.0;
tm_thick.moho_depth = 32.0;
tm_thick.total_depth = 70.0;

cases = {tm_thin, tm_mod, tm_thick};

for ic = 1:3
    tm = cases{ic};
    theta = tm.theta;
    lb = prior.bounds.lower;
    ub = prior.bounds.upper;
    for i = 1:length(theta)
        if theta(i) < lb(i) || theta(i) > ub(i)
            error('%s: param %d = %.4f outside [%.4f, %.4f]', tm.case_name, i, theta(i), lb(i), ub(i));
        end
    end
    vs = theta(prior.idx.vs);
    for i = 1:(length(vs)-1)
        if vs(i+1) < vs(i)
            error('%s: Vs monotonicity violated at layer %d', tm.case_name, i);
        end
    end
    depth = sum(theta(prior.idx.h));
    if abs(depth - tm.total_depth) > 0.01
        error('%s: depth %.2f != expected %.2f', tm.case_name, depth, tm.total_depth);
    end
    fprintf('%s validated.\n', tm.case_name);
end
end


function model_matrix = build_model_matrix(h, vs)
n = numel(vs);
model_matrix = zeros(n, 4);
for i = 1:n
    if i <= numel(h), model_matrix(i,1) = h(i); else, model_matrix(i,1) = 0; end
    model_matrix(i,3) = vs(i);
    vp  = 0.9409 + 2.0947*vs(i) - 0.8206*vs(i)^2 + 0.2683*vs(i)^3 - 0.0251*vs(i)^4;
    rho = 1.6612*vp - 0.4721*vp^2 + 0.0671*vp^3 - 0.0043*vp^4 + 0.000106*vp^5;
    vp  = max(vp, vs(i)*1.5);
    rho = max(rho, 1.5);
    model_matrix(i,2) = vp;
    model_matrix(i,4) = rho;
end
end


function config = build_forward_config(data)
config.use_hvsr  = isfield(data,'hvsr')  && isfield(data.hvsr,'f')  && ~isempty(data.hvsr.f);
config.use_ellip = isfield(data,'ellip') && isfield(data.ellip,'T') && ~isempty(data.ellip.T);
config.use_cph   = isfield(data,'cph')   && isfield(data.cph,'T')   && ~isempty(data.cph.T);
config.use_ugr   = isfield(data,'ugr')   && isfield(data.ugr,'T')   && ~isempty(data.ugr.T);
config.hvsr.nf = 100; config.hvsr.fmin = 0.1; config.hvsr.fmax = 30;
config.hvsr.nmr = 10; config.hvsr.nml = 10; config.hvsr.nks = 1000;
config.ellip.nf = 100; config.disp.nmode = 0;
end


function fwd_data = build_forward_data(data)
fwd_data = struct();
if isfield(data,'hvsr') && ~isempty(data.hvsr.f)
    fwd_data.hvsr.f = data.hvsr.f(:); fwd_data.hvsr.obs = data.hvsr.obs(:); fwd_data.hvsr.sig = data.hvsr.sig(:);
end
if isfield(data,'ellip') && ~isempty(data.ellip.T)
    fwd_data.ellip.T = data.ellip.T(:); fwd_data.ellip.obs = data.ellip.obs(:); fwd_data.ellip.sig = data.ellip.sig(:);
end
if isfield(data,'cph') && ~isempty(data.cph.T)
    fwd_data.cph.T = data.cph.T(:); fwd_data.cph.obs = data.cph.obs(:); fwd_data.cph.sig = data.cph.sig(:);
end
if isfield(data,'ugr') && ~isempty(data.ugr.T)
    fwd_data.ugr.T = data.ugr.T(:); fwd_data.ugr.obs = data.ugr.obs(:); fwd_data.ugr.sig = data.ugr.sig(:);
end
end


function plot_synthetic(syn_data, tm, prior, outdir)
fig = figure('Position', [100,100,1400,800], 'Visible', 'off');

subplot(2,3,1);
semilogx(syn_data.hvsr.f, tm.clean.hvsr, 'b-', 'LineWidth', 2); hold on;
errorbar(syn_data.hvsr.f, syn_data.hvsr.obs, syn_data.hvsr.sig, 'k.', 'MarkerSize', 6, 'CapSize', 0);
xlabel('Frequency (Hz)'); ylabel('HVSR'); title('HVSR'); xlim([0.1 30]); grid on;

subplot(2,3,2);
plot(syn_data.ellip.T, tm.clean.ellip, 'b-', 'LineWidth', 2); hold on;
errorbar(syn_data.ellip.T, syn_data.ellip.obs, syn_data.ellip.sig, 'k.', 'MarkerSize', 6, 'CapSize', 0);
xlabel('Period (s)'); ylabel('Ellipticity'); title('Ellipticity'); grid on;

subplot(2,3,4);
plot(syn_data.cph.T, tm.clean.cph, 'b-', 'LineWidth', 2); hold on;
errorbar(syn_data.cph.T, syn_data.cph.obs, syn_data.cph.sig, 'k.', 'MarkerSize', 6, 'CapSize', 0);
xlabel('Period (s)'); ylabel('Phase Velocity (km/s)'); title('Phase Velocity'); grid on;

subplot(2,3,5);
plot(syn_data.ugr.T, tm.clean.ugr, 'b-', 'LineWidth', 2); hold on;
errorbar(syn_data.ugr.T, syn_data.ugr.obs, syn_data.ugr.sig, 'k.', 'MarkerSize', 6, 'CapSize', 0);
xlabel('Period (s)'); ylabel('Group Velocity (km/s)'); title('Group Velocity'); grid on;

subplot(2,3,3);
h_true = tm.theta(prior.idx.h);
vs_true = tm.theta(prior.idx.vs);
z = [0; cumsum(h_true)];
for i = 1:length(vs_true)
    zt = z(i);
    if i < length(vs_true), zb = z(i+1); else, zb = z(end)+5; end
    plot([vs_true(i) vs_true(i)], [zt zb], 'b-', 'LineWidth', 2); hold on;
    if i < length(vs_true), plot([vs_true(i) vs_true(i+1)], [zb zb], 'b-', 'LineWidth', 2); end
end
set(gca, 'YDir', 'reverse');
xlabel('Vs (km/s)'); ylabel('Depth (km)'); title('True Vs Model');
xlim([0 5]); ylim([0 75]); grid on;

subplot(2,3,6);
info = sprintf('Case: %s\nSed: %.2f km\nMoho: %.1f km\nTotal: %.1f km\nNoise: independent (constant abs)', ...
    tm.case_name, tm.sed_thickness, tm.moho_depth, tm.total_depth);
text(0.1, 0.9, info, 'VerticalAlignment', 'top', 'FontSize', 10, 'FontName', 'FixedWidth', 'Units', 'normalized');
axis off; title('Info');

sgtitle(tm.description, 'FontSize', 14, 'FontWeight', 'bold');
filename = fullfile(outdir, sprintf('synth_%s.png', tm.case_name));
saveas(fig, filename);
fprintf('Figure: %s\n', filename);
close(fig);
end
