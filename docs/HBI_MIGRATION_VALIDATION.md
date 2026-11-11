# HBI packaging validation

Recorded 2026-11-11T17:17:34-05:00. MATLAB R2022a, macOS. This covers source migration and
path setup, not a scientific/native solver certification.

## Executed checks

- `validate_hbi_package`: PASS; 40 active MATLAB files checked for syntax,
  30 dependencies resolved within this package/MATLAB, no outside project
  dependency in the five drivers' dependency graph.
- Constructed a four-block in-memory observation structure, built the 19-parameter
  prior, initialized a feasible model, evaluated its noise prior and checked one
  feasible reflected proposal for each of the 19 structural parameters. PASS.
- Added all old repository paths recursively, then invoked production setup:
  historical paths excluded and active engine/forward names resolved correctly.
- Explicitly located installed `HVf` and `surf96` using `command -v`, without
  executing either native calculator. Original system PATH retained. PASS.
- Missing native directory and a competing prior function in the current
  directory both raised the intended errors. PASS.
- All 277 imported local source files still match their original recorded
  SHA-256 hashes in Downloads. All previous GitHub HBI files are byte-identical
  in the archive. Both source shared libraries contain 71 identical `.m` files.
- Reviewed the nine packaged files differing from their source: changes are
  path plumbing, the c8 declaration, driver input checks, scratch directory,
  labels and removal of `exit`. Sampler/forward numerical blocks retained.
- Checked imported MATLAB source for GitHub/AWS credential and private-key
  patterns; no matches. Native binaries and generated outputs excluded.

`git diff --cached --check` reports 287 inherited whitespace/EOF
notices in imported source (no new setup/validation/documentation files). These
were retained to preserve source/archive fidelity; this is not a clean whitespace
check. No binary or generated artifacts are staged.

## Local evidence

- `/private/tmp/hbi_package_validation.log`
- `/private/tmp/hbi_package_validation.mat`
- `/private/tmp/hbi_packaging_edge_checks.m`
- `/private/tmp/hbi_packaging_edge_checks.log`

MATLAB emitted its existing startup warning about a missing OneDrive Documents/
MATLAB directory before package setup. The package itself contains no absolute
Expanse/OneDrive/Downloads paths in active MATLAB code.

No native forward calculation, synthetic generation or full/short MCMC inversion
was executed. No production result directory was changed. See
[known limitations](HBI_MIGRATION_NOTES.md) for unvalidated inherited behavior.
