function prior = c1_define_hbi_prior()
% Define HBI prior for 6-layer model
% Using original AGU bounds that successfully fit the data
%
% Layer structure:
%   Layer 1: Very shallow sediments (5-300m)
%   Layer 2: Shallow sediments (20-800m)
%   Layer 3: Deep sediments (100m-3km)
%   Layer 4: Upper/middle crust (3-25km)
%   Layer 5: Lower crust (10-45km)
%   Layer 6: Upper mantle (half-space)

prior.n_layers = 6;
prior.n_thickness = 5;
prior.n_velocity = 6;
prior.n_params = 11;

prior.use_hierarchical = true;

% Parameter names
prior.param_names = {'h1', 'h2', 'h3', 'h4', 'h5', ...
                     'Vs1', 'Vs2', 'Vs3', 'Vs4', 'Vs5', 'Vs6'};

% Parameter units
prior.param_units = {'km', 'km', 'km', 'km', 'km', ...
                     'km/s', 'km/s', 'km/s', 'km/s', 'km/s', 'km/s'};

% Index ranges
prior.idx.h = 1:5;
prior.idx.vs = 6:11;

% Hard bounds - ORIGINAL AGU VALUES THAT WORKED
%   h1      h2      h3      h4      h5
h_min = [0.005,  0.02,   0.10,   3.0,    10.0]';
h_max = [0.300,  0.80,   3.00,   25.0,   45.0]';

%   Vs1     Vs2     Vs3     Vs4     Vs5     Vs6
vs_min = [0.10,   0.20,   0.40,   2.50,   2.80,   3.20]';
vs_max = [1.80,   2.20,   3.00,   4.20,   4.60,   5.20]';

prior.hard_min = [h_min; vs_min];
prior.hard_max = [h_max; vs_max];

% Monotonicity enforced for all velocities
prior.enforce_monotonicity = true;
prior.monotonic_start_idx = 6;

% Initial values - ORIGINAL AGU VALUES
h_init = [0.03, 0.17, 0.53, 10.27, 24.0]';
vs_init = [0.50, 0.80, 0.99, 3.53, 3.73, 4.40]';

prior.mu_theta_init = [h_init; vs_init];

% Prior standard deviations (75% of range - original value)
param_range = prior.hard_max - prior.hard_min;
prior.prior_std = 0.75 * param_range;

% Inverse-Wishart hyperprior for Sigma_theta
prior.nu_0 = 13;
prior.Psi_0 = diag(prior.prior_std.^2);

% Inverse-Gamma hyperprior for noise variances
prior.noise.alpha_0 = 1.0;
prior.noise.beta_0 = 0.01;

% Noise parameter specifications
prior.noise.names = {'sigma_hvsr', 'sigma_ellip', 'sigma_cph', 'sigma_ugr'};
prior.noise.n_noise = 4;
prior.noise.min = [0.01, 0.01, 0.01, 0.01]';
prior.noise.max = [2.0, 2.0, 0.5, 0.5]';
prior.noise.init = [0.30, 0.10, 0.05, 0.08]';

% Vp/Vs settings (use Brocher for now)
prior.vpvs.use_brocher = true;
prior.vpvs.values = [2.0, 1.9, 1.80, 1.73, 1.73, 1.77]';
prior.vpvs.min = [1.7, 1.7, 1.70, 1.69, 1.69, 1.75]';
prior.vpvs.max = [2.5, 2.3, 2.00, 1.78, 1.78, 1.80]';

% MH step sizes - ORIGINAL AGU VALUES
prior.step_size = [0.01, 0.03, 0.10, 1.5, 2.0, ...
                   0.08, 0.10, 0.12, 0.10, 0.10, 0.08]';

% MCMC settings
prior.mcmc.n_iterations = 100000;
prior.mcmc.burn_in = 40000;
prior.mcmc.thin = 20;

prior.paths.base = '/Users/birotimi/Downloads/HVSR-Joint-Inversion';
prior.paths.bin = fullfile(prior.paths.base, 'AGU_models', 'bin_v3.30_new');

end