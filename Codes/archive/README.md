# Historical HBI source — reference only

These files are retained so the production cleanup does not erase earlier work.
Do not add this directory recursively to MATLAB's path.

- `HBI_github_main/`: the former `Codes/HBI` directory, preserved byte-for-byte
  from GitHub commit `de757a613ec688b0a40248041cbdce764dacb9f8`.
- `setup_paths_github_main.m`: the previous OneDrive-specific setup function.
- `local_reference/functions_hbi_new/`: older undamped/tempered engines, delayed
  rejection variants, comparison drivers, tests and old run folders from Downloads.
- `local_reference/scripts/`: non-production drivers and export scripts beside
  the current five run scripts. Some reference files belong to earlier experiments.
- `local_reference/forward/`: undamped forward dispatcher and HVSR wrapper.
- `local_reference/New_Real_Data_Inv/...`: original v1 synthetic generator.

Reference files retain original paths and behavior, and are not a standalone
supported workflow. Unused portions of the duplicate 71-file Josh library remain
in the untouched Downloads source, rather than being copied twice into this repo.
See `docs/hbi_import_manifest.json` for the exact source/destination inventory.
Other existing GitHub folders (`Jan-29`, `Jan_20_MH-Gibbs`, `Jan_24_Kenna`,
`Expanse_codes`, plotting and 3D models) were not reorganized in this HBI cleanup.
