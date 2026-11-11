function report = validate_hbi_package()
%VALIDATE_HBI_PACKAGE Check packaging without native forwards or an inversion.
% Exercises MATLAB resolution, dependency closure, priors and proposals only.
% Run from a fresh MATLAB session after adding Codes/HBI to the path.
paths = setup_hbi_paths(false);
hbi = fileparts(mfilename('fullpath'));
files = dir(fullfile(hbi, '**', '*.m'));
report.files_checked = numel(files);
report.analyzer_errors = {};
for k = 1:numel(files)
    filename = fullfile(files(k).folder, files(k).name);
    messages = checkcode(filename, '-id');
    for j = 1:numel(messages)
        if strcmp(messages(j).id, 'SYNER')
            report.analyzer_errors{end+1} = sprintf('%s:%d %s', filename, messages(j).line, messages(j).message);
        end
    end
end
assert(isempty(report.analyzer_errors), 'HBI:SyntaxError', '%s', strjoin(report.analyzer_errors, newline));

% Dependency analysis must resolve project code only within this package.
entrypoints = cellfun(@(name) fullfile(hbi,'scripts',name), ...
    {'run_real_30k_cyclic_damp.m','run_real_30k_damp_v2.m', ...
     'run_synth_30k_damp_v2.m','generate_ecm1_synthetics_v2.m','compare_damp_test.m'}, ...
    'UniformOutput',false);
[required, products] = matlab.codetools.requiredFilesAndProducts(entrypoints);
external = required(~startsWith(required, [hbi filesep]) & ~startsWith(required, [matlabroot filesep]));
assert(isempty(external), 'HBI:ExternalDependency', 'Unexpected project dependencies: %s', strjoin(external,newline));
report.dependencies = required;
report.products = {products.Name};

% A small in-memory observation structure, with no forward calculation.
data.hvsr = struct('f',[0.2;1;10], 'obs',[1;2;1], 'sig',0.1*ones(3,1));
data.ellip = struct('T',[3;10;25], 'obs',ones(3,1), 'sig',0.05*ones(3,1));
data.cph = struct('T',[9;20;35], 'obs',3*ones(3,1), 'sig',0.03*ones(3,1));
data.ugr = struct('T',[3;10;25], 'obs',3*ones(3,1), 'sig',0.05*ones(3,1));
old_rng = rng; cleanup_rng = onCleanup(@() rng(old_rng)); %#ok<NASGU>
rng(51);
prior = c1_define_hbi_prior(data);
assert(prior.n_params == 19 && numel(prior.idx.h) == 9 && numel(prior.idx.vs) == 10);
assert(strcmp(prior.paths.functions, paths.functions));
model = c2_initialize_hbi_model(prior);
assert(c4_check_feasibility_internal(model.theta, prior));
assert(isfinite(compute_log_prior_sigma(model.sigma_e, prior)));
for j = 1:prior.n_params
    [theta, changed, feasible] = c5_perturb_theta(model.theta, prior, j, 1);
    assert(changed == j && feasible && c4_check_feasibility_internal(theta,prior));
end
assert(~c4_check_feasibility_internal(prior.bounds.lower - 1, prior));
report.native_forward_executed = false;
report.inversion_executed = false;
report.passed = true;
fprintf('[validate] PASS: %d MATLAB files, %d resolved dependencies, prior/initialization/19 proposals.\n', ...
    report.files_checked, numel(required));
fprintf('[validate] Native solvers and the MCMC likelihood/acceptance rule were not validated by this check.\n');
end
