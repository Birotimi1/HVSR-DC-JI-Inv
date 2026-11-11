# Production damped HBI for SESAME

This is the working fixed-dimensional, isotropic HBI workflow imported from
`hbi_all_codes/Codes/Mod5_HBI/functions_hbi_new` on 2026-11-11. It jointly fits
HVSR, Rayleigh ellipticity, Rayleigh phase velocity and Rayleigh group velocity.
It has nine finite layers plus a halfspace: nine thicknesses and ten Vs values.
It does not include receiver functions or transdimensional moves.

The scientific code blocks remain in the engine and driver files. The cleanup
changes path configuration, one function-name mismatch, launch-input checks and
misleading labels. It does not change the likelihood, priors, proposal rules,
damping, sampling schedules or numerical forward calculations. See
[known behavior](../../docs/HBI_MIGRATION_NOTES.md) before interpreting this as a
newly validated sampler. Original files in Downloads remain untouched.

## Layout

- `c0_...m` through `c8_...m`: active engine, directly readable/editable.
- `Functions/`: six HBI helpers and one canonical collection of 14 shared helpers.
- `forward/`: the five forward wrappers requested for this package.
- `scripts/`: five production/test drivers, with their code blocks intact.
- `setup_hbi_paths.m`: explicit path selection and optional executable discovery.
- `validate_hbi_package.m`: lightweight packaging check, without native forwards.
- `../archive/`: historical source; never added by production setup.

Do not use `addpath(genpath(repo))`. Other historical engines elsewhere in
`Codes/` also define names such as `c1_define_hbi_prior`. Setup selects only this
package and rejects a competing file in the current working directory.

## Configuration and launch

From a fresh MATLAB session, set the checkout location and the external resources.
Use absolute paths. CPS must be a complete installation, including the programs
called internally by `surf96`; `HVf` must support `-apsv` and `-ash`.

```matlab
repo = '/absolute/path/to/HVSR-DC-JI-Inv';
addpath(fullfile(repo, 'Codes'));
setenv('HBI_CPS_BIN', '/absolute/path/to/CPS/bin');
setenv('HBI_HVF_BIN', '/absolute/path/to/HVf/bin');
setenv('HBI_DATA_FILE', '/absolute/path/to/sta_datapack.mat');
setenv('HBI_RESULTS_DIR', '/absolute/path/to/results');
setenv('HBI_SYNTH_DIR', '/absolute/path/to/synthetics');
setup_paths(true);  % Resolves executable names; does not run either solver.
```

| Setting | Default when unset |
| --- | --- |
| `HBI_DATA_FILE` | `<repo>/DATA/sta_datapack.mat` |
| `HBI_SYNTH_DIR` | `<repo>/DATA/synthetics` |
| `HBI_RESULTS_DIR` | `<repo>/results/HBI` |
| `HBI_CPS_BIN`, `HBI_HVF_BIN` | Executables already on system `PATH` |

The code/data paths are separate. Existing station data and old result directories
can be used by setting these variables; the cleanup does not relocate those data.
Native binaries, input MAT files and generated runs are not committed.

For one real-data chain:

```matlab
setenv('STATION', 'E02');
setenv('CHAIN_ID', '1');
run_real_30k_cyclic_damp
```

For the alternate result tag, run `run_real_30k_damp_v2`. Both drivers currently
use the same damped engine/settings; their tags are not evidence of different
numerical damping. Each driver launches **one chain**, 30,000 iterations,
15,000 burn-in and thinning by 20. To run ten chains, launch separate MATLAB
processes with `CHAIN_ID=1` through `10`, giving each its own chain directory.
Do not launch two jobs with the same station/case, tag and chain ID.

For synthetics:

```matlab
generate_ecm1_synthetics_v2  % Three prescribed ECM1-style models; native forwards.
setenv('CASE_NAME', 'ecm1_thin'); % or ecm1_moderate / ecm1_thick
setenv('DATA_TYPES', 'all');
setenv('CHAIN_ID', '1');
run_synth_30k_damp_v2
```

The generator defines its model vectors inside the script; it does not read an
ECM1 grid. All three have 70 km total finite-layer thickness plus a halfspace.
The thin model has 0.05 km nominal sediment and a 40 km nominal Moho.
Input/output synthetic MAT files and PNGs use `<HBI_SYNTH_DIR>/data`; fixed-name
native files are generated in `<HBI_SYNTH_DIR>/scratch`. Synthetic generation
must run once at a time for each synthetic directory.

`DATA_TYPES` also accepts `hvsr_only`, `ellip_only`, `disp_only`, `hvsr_ellip`,
`hvsr_disp`, `ellip_disp`, `no_hvsr`, `no_ellip`, `no_ugr` and `no_cph`.

Real results are written under `<HBI_RESULTS_DIR>/<station>_<tag>/chainNN/`.
Synthetic results use `<case>_<DATA_TYPES>_damp_v2/chainNN/`. The preserved engine
writes `checkpoint.mat` there every 2,000 iterations and auto-loads it if present.
Use a new results root for a new experiment; checkpoint compatibility is not
validated by this legacy engine. Run `compare_damp_test` to compare the two real
result tags for its five listed stations; it no longer exits MATLAB.

## Workflow and function responsibilities

| Stage | File | Responsibility |
| --- | --- | --- |
| Observations | `scripts/run_real_30k_cyclic_damp.m` | Loads `sta` from the configured datapack, selects one station and extracts four data blocks. |
| Synthetic data | `scripts/generate_ecm1_synthetics_v2.m` | Defines three models, calls damped forwards, adds noise and saves `syn_data`/`true_model`. |
| Synthetic observations | `scripts/run_synth_30k_damp_v2.m` | Loads the generated case, selects observable combinations, configures and runs one chain. |
| Prior | `c1_define_hbi_prior.m` | Defines 19 bounded structural parameters, monotonic Vs, four noise multipliers, optional correlation lengths and defaults. Drivers override MCMC settings. |
| Prior visualization | `c0_build_empirical_prior.m` | Samples and summarizes an empirical prior profile. Optional utility, not called by the production drivers. |
| Chain dispatch | `c8_run_multi_chain_cyclic_damp.m` | Seeds and dispatches chain(s), optionally collates results. Production drivers request one chain per job. |
| Initialization | `c2_initialize_hbi_model.m` | Draws a feasible starting model; sets noise multipliers to one. |
| MCMC | `c7_run_mcmc_cyclic_damp.m` | Updates a structural/noise parameter, manages cyclic burn-in, probes, storage, diagnostics and checkpoints. |
| Feasibility | `c4_check_feasibility_internal.m` | Checks bounds, positive thicknesses and monotonic Vs. |
| First proposal | `c5_perturb_theta.m` | Reflects a single Gaussian perturbation inside global/neighbor bounds. |
| Second proposal | `Functions/delayed_rejection_damp.m` | Tries a targeted thickness/velocity compensation after a rejected first proposal, using the original acceptance implementation. |
| Likelihood | `c3_compute_likelihood_damp.m` | Builds `[h,Vp,Vs,rho]`, runs forwards and combines per-dataset Gaussian likelihoods with hierarchical uncertainty multipliers. |
| Forward dispatch | `forward/forward_model_damp.m` | Runs HVSR and ellipticity; extends the model for dispersion and calls `dispR_surf96` directly. |
| HVSR | `forward/forward_hvsr_dfa_damp.m` | Calls `calc_HVf_SW_BW_damp`/`HVf`, then interpolates H/V to observed frequencies. |
| Ellipticity | `forward/forward_ellipticity.m` | Calls `calc_HVf_SW`/`HVf` with one Rayleigh mode and no Love modes. |
| Dispersion utilities | `forward/forward_dispersion_phv.m`, `forward_dispersion_grv.m` | Standalone phase/group wrappers retained for direct use; not called by the active dispatcher. |
| Noise prior | `Functions/prior_sigma_from_data.m`, `compute_log_prior_sigma.m` | Identify available observations and define/evaluate noise-multiplier priors. |
| Tracking | `Functions/make_accept_info.m` | Allocates acceptance, temperature and sample-validity records. |
| Collation | `Functions/collate_chain_results.m` | Combines chains, filters flagged samples, summarizes parameters and computes Rhat. |

Observations use column vectors: `hvsr.f` in Hz; `ellip.T`, `cph.T`, `ugr.T` in
seconds; each block has `.obs` and `.sig`. Phase/group velocities are km/s;
HVSR/ellipticity are dimensionless. Thickness/Vp/Vs/density matrices are
km, km/s, km/s and g/cm³; the HVf writers convert to SI.

## Shared library and verification

Both source library folders contain 71 byte-identical MATLAB files. We retain
14 once, including `make_par_surf96`, `writedisp_surf96`, `writemod_surf96`,
`readdisp_surf96`, `calc_amplification_ellipticity_gamma`, `read_amp_ellip_gam96`
and `plotlayermods`, which complete the listed helpers' dependency branches.
The undamped `calc_HVf_SW_BW` is retained for legacy comparison, not called by the
production damped likelihood. Love-wave/Q helpers and water-layer interpolation
are optional utilities, not the active four-column Rayleigh inversion path.
Original author credits remain in the files, including Josh Russell, Yang Zha
and Ge Jin where present. External CPS/HVf installations remain separate.

Run `report = validate_hbi_package();` for syntax, resolution, dependency and
prior/proposal checks. This does not run an inversion or validate the inherited
acceptance mathematics. Import source paths and SHA-256 hashes are recorded in
[the manifest](../../docs/hbi_import_manifest.json). See
[validation record](../../docs/HBI_MIGRATION_VALIDATION.md) for checks actually run.
