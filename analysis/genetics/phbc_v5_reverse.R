# PHBC v5 reverse: K11_ALCOLIV target + NAFLD aux (bidirectional)
suppressPackageStartupMessages({
  library(pleioh2g)
  library(data.table)
})
options(warn = 1)

base_dir <- Sys.getenv("PHBC_BASE_DIR", unset = "")
if (!nzchar(base_dir)) stop("Set PHBC_BASE_DIR before running this script.")
sumstats_dir <- file.path(base_dir, "munged")
ld_path      <- file.path(base_dir, "ld_ref", "LDscore")
wld_path     <- file.path(base_dir, "ld_ref", "1000G_Phase3_weights_hm3_no_MHC")
hmp3_file    <- file.path(base_dir, "ld_ref", "w_hm3.snplist")
output_dir   <- file.path(base_dir, "results")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Reverse order: K11_ALCOLIV = target (index 1), NAFLD = aux (index 2)
phenotype <- c("K11_ALCOLIV", "NAFLD")
# sample_prev and population_prev must match phenotype order
sample_prev     <- c(0.0073, 0.0155)
population_prev <- c(0.01, 0.25)

cat("=== Bidirectional PHBC: K11_ALCOLIV target + NAFLD aux ===\n")

# Step 1: JK
cache_file <- file.path(output_dir, "G_jk_K11ALCOLIV_NAFLD.rds")
if (file.exists(cache_file)) {
  cat("Loading cached G_jk from", cache_file, "\n")
  G_jk <- readRDS(cache_file)
} else {
  munged <- setNames(lapply(phenotype, function(p) {
    fread(file.path(sumstats_dir, paste0(p, ".sumstats.gz")))
  }), phenotype)

  G_jk <- Cal_rg_h2g_jk_alltraits(
    n_block         = 25,
    hmp3            = hmp3_file,
    phenotype       = phenotype,
    munged_sumstats = munged,
    ld_path         = ld_path,
    wld_path        = wld_path,
    sample_prev     = sample_prev,
    population_prev = population_prev
  )
  saveRDS(G_jk, cache_file)
}

# Step 2: Bridge & run
h2_vector     <- colMeans(G_jk$h2array)
h2_vector_mat <- G_jk$h2array
Results_full_rg       <- apply(G_jk$rgarray, c(1,2), mean)
Results_full_rg_array <- G_jk$rgarray

cat("h2_vector:", paste(round(h2_vector, 5), collapse=", "), "\n")
cat("rg matrix:\n"); print(Results_full_rg)

# COR version
cat("\n--- pleiotropyh2_cor_computing_single (K11_ALCOLIV target, sample_rep=200) ---\n")
res_cor <- tryCatch({
  pleiotropyh2_cor_computing_single(
    G                     = 1,
    phenotype             = phenotype,
    h2_vector             = h2_vector,
    h2_vector_mat         = h2_vector_mat,
    Results_full_rg       = Results_full_rg,
    Results_full_rg_array = Results_full_rg_array,
    sample_rep            = 200
  )
}, error = function(e) {
  cat("ERROR:", conditionMessage(e), "\n")
  NULL
})

if (!is.null(res_cor)) {
  cat("\n=== K11_ALCOLIV -> NAFLD PHBC COR SUCCESS! ===\n")
  cat("Target disease:", res_cor$target_disease, "\n")
  cat("Target h2 (obs):", res_cor$target_disease_h2_est, "\n")
  cat("h2pleio uncorrected:", res_cor$h2pleio_uncorr,
      "(", round(res_cor$percentage_h2pleio_uncorr * 100, 2), "%)\n")
  cat("h2pleio CORRECTED:", res_cor$h2pleio_corr,
      "(", round(res_cor$percentage_h2pleio_corr * 100, 2), "%)\n")
  cat("Corrected Z:", res_cor$percentage_h2pleio_corr_Z, "\n")
  cat("Correction weight:", res_cor$corrected_weight, "\n")
  saveRDS(res_cor, file.path(output_dir, "phbc_K11ALCOLIV_NAFLD_cor.rds"))
}

cat("\n=== Done ===\n")
