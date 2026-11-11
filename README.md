# HVSR-DC-JI-Inv

SESAME joint inversion of HVSR, Rayleigh ellipticity, phase velocity and group
velocity using a fixed-layer hierarchical Bayesian model.

The active damped workflow is in **[Codes/HBI](Codes/HBI/README.md)**. Start there
for configuration, run scripts, dependencies and the function-by-function map.
Call `Codes/setup_paths.m` to select that package without historical duplicates.

The earlier HBI engine and unused local variants are preserved in
[Codes/archive](Codes/archive/README.md). Existing plotting, Expanse and older
experimental folders are retained. The CONUS transdimensional project is separate.

This cleanup preserves the production numerical algorithms. See
[scope and inherited issues](docs/HBI_MIGRATION_NOTES.md) and
[checks actually performed](docs/HBI_MIGRATION_VALIDATION.md). Native CPS/HVf
executables, station data and generated results remain external to Git.
