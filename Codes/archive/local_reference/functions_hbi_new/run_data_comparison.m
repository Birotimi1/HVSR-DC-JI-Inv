clear; clc; close all;

base = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion';
addpath(fullfile(base, 'Codes', 'Mod5_HBI', 'functions_hbi_new'));
addpath(fullfile(base, 'Codes', 'Mod1_forward_models'));
addpath(fullfile(base, 'AGU_models', 'functions'));
addpath(fullfile(base, 'Codes', 'functions'));
setenv('PATH', '/expanse/lustre/projects/syu127/brotimi/Inversion/bin:/usr/bin:/bin:/usr/sbin:/sbin');

tmpdir = fullfile(tempdir, sprintf('hbi_cmp_%d', feature('getpid')));
mkdir(tmpdir);
cd(tmpdir);
fprintf('Working directory: %s\n', tmpdir);

fprintf('Data Combination Comparison: moderate_sed\n');
fprintf('Started: %s\n\n', datestr(now));

[syn_data, true_model] = s1_generate_synthetic_data('moderate_sed', 'independent');

mcmc_base.n_iterations = 15000;
mcmc_base.burn_in = 5000;
mcmc_base.thin = 25;
mcmc_base.n_chains = 3;

outdir = '/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/Mod5_HBI/functions_hbi_new';

data_types = {'hvsr_only', 'hvsr_ellip', 'ellip_disp', 'hvsr_disp', 'disp_only', 'all'};
labels = {'HVSR only', 'HVSR+Ellip', 'Ellip+Disp', 'HVSR+Disp', 'Disp only', 'All four'};

for k = 1:length(data_types)
    fprintf('\n========================================\n');
    fprintf('Case %d/%d: %s\n', k, length(data_types), labels{k});
    fprintf('========================================\n');

    mcmc_opts = mcmc_base;
    mcmc_opts.data_types = data_types{k};

    results = s2_run_synthetic_inversion(syn_data, true_model, mcmc_opts);
    report = s3_evaluate_recovery(results);

    mat_file = sprintf('s2_results_moderate_sed_independent_%s.mat', data_types{k});
    png_file = sprintf('s3_recovery_moderate_sed_independent_%s.png', data_types{k});

    if exist(mat_file, 'file'), copyfile(mat_file, outdir); end
    if exist(png_file, 'file'), copyfile(png_file, outdir); end

    fprintf('Case %d/%d complete: %s\n', k, length(data_types), labels{k});
end

fprintf('\nAll cases complete: %s\n', datestr(now));
