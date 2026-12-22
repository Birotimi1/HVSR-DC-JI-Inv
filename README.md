# HVSR-DC-JI-Inv

SESAME joint inversion of HVSR, Rayleigh ellipticity, phase velocity and group
velocity using a fixed-layer hierarchical Bayesian model.

The active damped workflow is in **[Codes/HBI](Codes/HBI/README.md)**. Start there
for configuration, run scripts, dependencies and the function-by-function map.
Call `Codes/setup_paths.m` to select that package without historical duplicates.

The earlier HBI engine and unused local variants are preserved in
[Codes/archive](Codes/archive/README.md). Existing plotting, Expanse and older
experimental folders are retained. The CONUS transdimensional project is separate.

**Before starting a new inversion**, [build and verify HVf_real64](Codes/HBI/README.md#build-the-double-precision-hvf-solver)
and choose a fresh results directory. The active engine checks the executable
and screens solver failures. Older checkpoints lack the required build record.

For the original code migration, see
[scope and inherited issues](docs/HBI_MIGRATION_NOTES.md) and
[checks actually performed](docs/HBI_MIGRATION_VALIDATION.md). Native CPS/HVf
executables, station data and generated results remain external to Git.

## Final SESAME section figures

The selected median → linear interpolation → staged horizontal Gaussian route,
its validation limits, local code hashes and publication-export commands are
recorded in [the final section workflow](docs/SESAME_FINAL_SECTION_WORKFLOW.md).
See also the [20 November 2026 checkpoint](docs/daily/2026-11-20.md).
