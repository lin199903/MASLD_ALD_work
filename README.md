# FRM28 metabolic-alcohol liver convergence public code package

This repository contains a curated public-code snapshot for the manuscript:

**Reclassifying Metabolic-Alcohol Liver Convergence as a Bounded Stromal-Ductular Remodeling Program**

The package is intended as a reproducibility companion: it preserves analysis logic, public-data download/process scripts, and selected small artifacts required for module-preservation analyses. It is not a full submission package and does not redistribute copyrighted journal templates, published article PDFs, or raw public datasets.

## Package scope

Included:

- Core bulk-transcriptomic pipeline scripts
- Cross-platform preservation and robustness scripts
- Single-cell and spatial follow-up scripts
- PHBC/LDSC-adjacent genetics scripts used for the shared-heritability layer
- One archived preservation artifact: `artifacts/permutedStats-actualModules.RData`

Excluded:

- Credential-dependent MR/GWAS script from the source workspace because the original contained a hard-coded OpenGWAS JWT
- Machine-specific helper scripts and older journal-branch table builders
- Local caches, raw-data downloads, generated large outputs, and unrelated project directories
- Copyrighted source PDFs and journal template files

## Layout

Keep the top-level folder name `MASLD_ALD` unchanged when running scripts.

```text
MASLD_ALD/
  README.md
  .gitignore
  docs/
  scripts/
  analysis/
    genetics/
  artifacts/
  data/
    raw/          # generated/downloaded locally; ignored by git
    processed/    # generated locally; ignored by git
  output/
    data/         # generated locally; ignored by git
    figures/      # generated locally; ignored by git
    results/      # generated locally; ignored by git
    tables/       # generated locally; ignored by git
```

## Running assumptions

Scripts are normalized to run from the parent directory of `MASLD_ALD`, using paths such as `MASLD_ALD/output/...`.

Recommended invocation pattern:

```r
source("MASLD_ALD/scripts/00_run_all.R")
```

from the parent directory that contains the `MASLD_ALD` folder.

By default, `00_run_all.R` runs the core bulk-transcriptomic workflow and skips optional blocks that require additional external resources. Optional blocks can be enabled through environment variables before sourcing `00_run_all.R`:

```r
Sys.setenv(MASLD_ALD_RUN_OPTIONAL = "1")
Sys.setenv(MASLD_ALD_RUN_SCST_CORE = "1")
```

PHBC scripts under `analysis/genetics/` require external PHBC/LDSC resources and an explicit base directory:

```r
Sys.setenv(PHBC_BASE_DIR = "/path/to/phbc_resources")
```

## Important caveats

- This package was statically audited; it was not end-to-end rerun in this environment because `Rscript` was unavailable.
- Several analyses require public datasets downloaded from GEO and external genetics resources that are not bundled here.
- No `renv.lock` or container definition is included; package versions remain environment-dependent unless the user creates a local lockfile.
- The master run script skips credential-dependent MR/GWAS code because it is intentionally excluded from the public package.

## Public-release checks performed

- No included script contains the previously identified hard-coded OpenGWAS JWT.
- No copyrighted article PDF or journal template file is included.
- Obvious machine-specific absolute paths were removed from executable scripts retained in the package.
- The master run script was patched so it does not call excluded scripts and does not run optional external-resource blocks by default.
- Script paths were normalized for the documented parent-directory invocation pattern.

See `docs/AUDIT_REPORT.md` for details.
