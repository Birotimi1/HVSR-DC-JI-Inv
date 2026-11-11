# Scope and inherited behavior of the HBI cleanup

This is a source migration, not a new scientific validation of the old HBI
algorithm. The code is distinct from the CONUS transdimensional project.

## Changes made

- Replaced the obsolete GitHub HBI directory with the user's named damped engine,
  forward wrappers, five drivers and dependencies. Preserved the previous GitHub
  HBI files and local historical `.m` files under `Codes/archive/`.
- Consolidated the required parts of two byte-identical shared libraries.
- Replaced Expanse/OneDrive path assumptions with explicit package setup and
  environment settings. Preserved system PATH and reject competing active names.
- Corrected the primary declaration in `c8_run_multi_chain_cyclic_damp.m`, which
  was still named `c8_run_multi_chain` in the source file.
- Reject non-integer chain IDs and ambiguous station substring matches.
- Use a separate scratch directory for fixed-name synthetic-generation files.
- Corrected 50 km labels to 70 km without changing any model vectors. Both
  comparison labels now name their actual result tags; removed MATLAB `exit`.

## Existing issues/limitations retained for a separate algorithm review

These are observations from the imported source, not failures introduced by the
cleanup and not claims that they have been fixed.

1. `delayed_rejection_damp` uses `(logL_trial-logL_current)+log(tau)` at both
   stages. Stage two does not include the general delayed-rejection proposal and
   first-stage rejection-probability terms. Do not describe it as a demonstrated
   detailed-balance-preserving delayed-rejection sampler without a separate
   derivation/change. The targeted compensation options are preserved exactly.
2. `c7` retains post-burn-in probes and state-dependent sample discarding.
   These affect how retained samples should be interpreted; this migration
   does not establish posterior stationarity.
3. `c7` uses a fixed `checkpoint.mat` in the working directory. It saves neither
   RNG state nor prediction arrays, and does not validate data/prior/source
   identity before resuming. Its restored trajectory/predictions therefore are
   not guaranteed to match an uninterrupted run. Use a new directory for a new
   experiment. Multi-chain `c8` calls share working filenames; use the provided
   single-chain-per-process drivers with distinct `CHAIN_ID` directories.
4. After accepted structural proposals, `c7` updates the total likelihood but
   not the local `log_L_comp` value before writing its internal diagnostics.
   The component/Phi/Nd sample arrays are not attached to final `results` in the
   original file. They should not be treated as independently checked output.
5. `c3` accepts model-dependent partial prediction coverage (25% for HVSR,
   50% for the other blocks), with prefix handling for HVSR/ellipticity. Failed
   likelihoods use the finite sentinel `-1e10`. Neither policy was changed.
6. Optional correlated likelihood caching checks matrix size rather than the
   full retained-data mask. Production drivers turn correlated noise off.
7. `c0` sorts independent bounded Vs draws then rejects infeasible draws. This
   does not establish that it samples the same ordered uniform prior as `c2`.
   It is an optional visualization utility, not part of the production driver.
8. The synthetic generator uses an HVSR numerical grid with configured limits
   0.1–30 Hz; the inversion config starts at 1/3–25 Hz and expands to observed
   frequencies. Damping and mode counts agree, but the numerical grids differ.
   Both real drivers currently have the same settings except the result tag.
9. The forward dispatcher appends a fixed mantle extension for dispersion only;
   HVSR/ellipticity use the original model. Standalone phase/group wrappers do
   not add this extension. This physical-consistency question remains open.
10. Native wrappers use fixed filenames in the current directory and do not
    consistently check external exit status. Native correctness was not retested
    for this packaging task. Optional Love/Q routines need `gtimeout`; the
    six-column Q/group branch of `dispR_surf96` assigns `grv`, not its `phv`
    output. `layerizemod_interp` assumes a water layer. These branches are outside
    the active four-column Rayleigh production route and remain unmodified.

The manifest records exact source and packaged hashes, so numerical changes can
be distinguished from this migration. The full production inversion is user-run;
no inversion or synthetic forward dataset was generated during the cleanup.
