##############################################################
# FRM28 MASLD-ALD Study
# Script 00: Master run file for the public GitHub package
#
# Usage:
#   source("MASLD_ALD/scripts/00_run_all.R")
#
# Notes:
#   - Some analyses require external public datasets or PHBC/LDSC resources.
#   - MR/GWAS credential-dependent code is intentionally not included in the
#     public package; run those analyses separately with environment variables.
##############################################################

source_if_exists <- function(path, required = TRUE) {
  if (file.exists(path)) {
    message("Running: ", path)
    source(path)
  } else if (required) {
    stop("Required script is missing: ", path)
  } else {
    message("Skipping optional script not included in public package: ", path)
  }
}

run_optional <- Sys.getenv("MASLD_ALD_RUN_OPTIONAL", unset = "0") == "1"
run_scst_scaffold <- Sys.getenv("MASLD_ALD_RUN_SCST", unset = "0") == "1"
run_scst_core <- Sys.getenv("MASLD_ALD_RUN_SCST_CORE", unset = "0") == "1"
run_scst_extended <- Sys.getenv("MASLD_ALD_RUN_SCST_EXT", unset = "0") == "1"
run_ext_robust <- Sys.getenv("MASLD_ALD_RUN_EXT_ROBUST", unset = "0") == "1"

cat("=== FRM28 MASLD-ALD public pipeline start ===
")
cat("Optional blocks:", ifelse(run_optional, "ON", "OFF"), "
")
cat("scRNA/ST scaffold:", ifelse(run_scst_scaffold, "ON", "OFF"), "
")
cat("scRNA/ST core:", ifelse(run_scst_core, "ON", "OFF"), "
")
cat("scRNA/ST extended:", ifelse(run_scst_extended, "ON", "OFF"), "
")
cat("External robustness:", ifelse(run_ext_robust, "ON", "OFF"), "

")

# Core bulk and preservation analyses included in this public package.
source_if_exists("MASLD_ALD/scripts/01_download_ALD_data.R")
source_if_exists("MASLD_ALD/scripts/02_reparse_GSE135251.R")
source_if_exists("MASLD_ALD/scripts/03_process_ALD_datasets.R")
source_if_exists("MASLD_ALD/scripts/04_DEG_both_diseases.R")
source_if_exists("MASLD_ALD/scripts/05_WGCNA_and_intersection.R")
source_if_exists("MASLD_ALD/scripts/05b_preservation_and_hubs.R")

# Credential-dependent MR/GWAS code is intentionally excluded.
message("Skipping MR/GWAS script: not included in the public package.")

source_if_exists("MASLD_ALD/scripts/07_validation_enrichment.R")
source_if_exists("MASLD_ALD/scripts/08_main_figures.R")

if (run_optional) {
  source_if_exists("MASLD_ALD/scripts/09_cell_deconvolution.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/10_GSE103580_ALD_spectrum.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/11_direct_contrast.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/12_GSE126848_brown_validation.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/29_revision_sensitivity_analyses.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/30_external_AH_bulk_extension.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/31_GSE270042_longitudinal_validation.R", required = FALSE)
}

if (run_scst_scaffold) {
  source_if_exists("MASLD_ALD/scripts/13_scst_upgrade_scaffold.R", required = FALSE)
}

if (run_scst_core) {
  source_if_exists("MASLD_ALD/scripts/14_download_scst_core_data.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/15_GSE202379_sc_anchor_pseudobulk.R", required = FALSE)
}

if (run_scst_extended) {
  source_if_exists("MASLD_ALD/scripts/16_cell_communication_contextualization.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/17_GSE278662_spatial_contextualization.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/18_build_fig6_panel_set.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/19_GSE236382_annotation_and_comm.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/20_build_fig7cd_dual_topology.R", required = FALSE)
  source_if_exists("MASLD_ALD/scripts/21_build_fig7_abcd_unified.R", required = FALSE)
}

if (run_ext_robust) {
  source_if_exists("MASLD_ALD/scripts/23_external_robustness_gse240729.R", required = FALSE)
}

cat("
=== FRM28 MASLD-ALD public pipeline complete ===
")
cat("Outputs: MASLD_ALD/output/
")
