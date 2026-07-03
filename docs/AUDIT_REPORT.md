# Public package audit report

## Summary

This curated package is suitable as a GitHub upload candidate after the user chooses a repository license and, ideally, adds a reproducible R environment file. The original source workspace was not suitable for direct publication; this package removes the main blockers identified during static inspection.

## Primary findings and resolutions

1. The original source workspace contained a hard-coded OpenGWAS JWT in `scripts/06_MR_GWAS.R`.
   - Resolution: the file is excluded from this public package. The master run script skips MR/GWAS rather than calling the excluded file.

2. The original source workspace mixed current-manuscript code with older journal branches and legacy figure/table scripts.
   - Resolution: only a CSBJ/FRM28-relevant subset is included.

3. Some helper or diagnostic scripts used machine-specific absolute paths such as `D:\Tex\...` or `E:/Tex/...`.
   - Resolution: executable scripts with unresolved absolute paths were removed or patched; retained PHBC scripts require `PHBC_BASE_DIR` to be set explicitly.

4. The previous package README referenced excluded or non-existing directories/scripts.
   - Resolution: README and `00_run_all.R` were rewritten to match the public package contents.

5. Several optional scripts used paths that assumed execution from inside a script/workspace subdirectory.
   - Resolution: retained scripts were normalized to the documented parent-directory invocation pattern, and optional blocks are disabled by default in `00_run_all.R`.

6. End-to-end execution has not been validated in this environment because `Rscript` was unavailable.
   - Residual risk: R syntax/runtime issues and package-version incompatibilities may remain until tested in a configured R environment.

## Secondary risks before public release

1. No license file is included. Without a license, GitHub users do not receive explicit reuse rights. Choose a license before release if reuse is intended.
2. No `renv.lock`, container image, or `sessionInfo()` capture is included in this package.
3. PHBC/LDSC scripts require external resources not bundled here.
4. Some scripts depend on generated intermediate `.rds` files; selective reruns may fail unless earlier pipeline stages have already completed.

## Included public package components

- `scripts/`: core bulk, preservation, validation, single-cell, spatial, and robustness scripts relevant to the current manuscript.
- `analysis/genetics/`: curated PHBC-related scripts requiring `PHBC_BASE_DIR`.
- `artifacts/permutedStats-actualModules.RData`: small manuscript-relevant preservation artifact.
- `docs/MANIFEST.csv`: package manifest.

## Excluded components

- `scripts/06_MR_GWAS.R`: excluded because the source version contained an embedded credential.
- Legacy JHEP/Nature helper scripts and branch-specific table builders.
- Local caches, raw downloads, generated large output folders, copyrighted PDFs, journal templates, and unrelated project directories.

## Recommended next steps

1. Add a license file after deciding the intended reuse terms.
2. Run `source("MASLD_ALD/scripts/00_run_all.R")` in a clean R environment.
3. Capture `sessionInfo()` or generate an `renv.lock`.
4. Document how restricted PHBC/LDSC input resources should be obtained or configured.
