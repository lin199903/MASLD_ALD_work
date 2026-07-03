# PHBC v5: Properly bridge Cal_rg_h2g_jk_alltraits output → pleiotropyh2_cor_computing_single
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

phenotype <- c("NAFLD", "K11_ALCOLIV")
sample_prev     <- c(0.0155, 0.0073)
population_prev <- c(0.25, 0.01)

# ── Step 1: Cal_rg_h2g_jk_alltraits ──
cat("=== Step 1: Cal_rg_h2g_jk_alltraits (n_block=25) ===\n")

# Try loading cached version first
cache_file <- file.path(output_dir, "G_jk_NAFLD_K11ALCOLIV.rds")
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

cat("G_jk names:", paste(names(G_jk), collapse=", "), "\n")
cat("h2array dim:", paste(dim(G_jk$h2array), collapse=" x "), "\n")
cat("rgarray dim:", paste(dim(G_jk$rgarray), collapse=" x "), "\n")
if (!is.null(G_jk$liah2array)) {
  cat("liah2array dim:", paste(dim(G_jk$liah2array), collapse=" x "), "\n")
}

# Print h2 estimates (observed scale)
cat("\nObserved-scale h2 (mean across blocks):\n")
h2_obs <- colMeans(G_jk$h2array)
print(h2_obs)

# Print liability-scale h2 if available
if (!is.null(G_jk$liah2array)) {
  cat("\nLiability-scale h2 (mean across blocks):\n")
  h2_lia <- colMeans(G_jk$liah2array)
  print(h2_lia)
}

# Print rg matrix
cat("\nGenetic correlation (mean rg across blocks):\n")
rg_mean <- apply(G_jk$rgarray, c(1,2), mean)
print(rg_mean)

# ── Step 2: Bridge to pleiotropyh2_cor_computing_single ──
cat("\n=== Step 2: pleiotropyh2_cor_computing_single (sample_rep=200) ===\n")

# Construct required inputs from JK output
h2_vector     <- colMeans(G_jk$h2array)          # named numeric, point estimates
h2_vector_mat <- G_jk$h2array                     # n_block × n_phenotypes
Results_full_rg       <- apply(G_jk$rgarray, c(1,2), mean)  # full-sample rg matrix
Results_full_rg_array <- G_jk$rgarray                          # 3D array

# Verify dimensions are consistent
stopifnot(length(phenotype) == length(h2_vector))
stopifnot(ncol(h2_vector_mat) == length(phenotype))
stopifnot(all(dim(Results_full_rg) == c(length(phenotype), length(phenotype))))
stopifnot(dim(Results_full_rg_array)[3] == nrow(h2_vector_mat))

cat("h2_vector:", paste(round(h2_vector, 5), collapse=", "), "\n")
cat("h2_vector_mat dim:", paste(dim(h2_vector_mat), collapse=" x "), "\n")
cat("Results_full_rg:\n")
print(Results_full_rg)
cat("Results_full_rg_array dim:", paste(dim(Results_full_rg_array), collapse=" x "), "\n")

# Run with bias correction
res_cor <- tryCatch({
  pleiotropyh2_cor_computing_single(
    G                     = 1,  # NAFLD is target (1st in phenotype vector)
    phenotype             = phenotype,
    h2_vector             = h2_vector,
    h2_vector_mat         = h2_vector_mat,
    Results_full_rg       = Results_full_rg,
    Results_full_rg_array = Results_full_rg_array,
    sample_rep            = 200
  )
}, error = function(e) {
  cat("ERROR (cor):", conditionMessage(e), "\n")
  NULL
})

if (!is.null(res_cor)) {
  cat("\n=== PHBC COR SUCCESS! ===\n")
  cat("Target disease:", res_cor$target_disease, "\n")
  cat("Selected aux:", res_cor$selected_auxD, "\n")
  cat("Target h2 (obs):", res_cor$target_disease_h2_est, "\n")
  cat("h2pleio uncorrected:", res_cor$h2pleio_uncorr, 
      "(", round(res_cor$percentage_h2pleio_uncorr * 100, 2), "%)\n")
  cat("h2pleio CORRECTED:", res_cor$h2pleio_corr,
      "(", round(res_cor$percentage_h2pleio_corr * 100, 2), "%)\n")
  cat("Corrected Z:", res_cor$percentage_h2pleio_corr_Z, "\n")
  cat("Correction weight:", res_cor$corrected_weight, "\n")
  saveRDS(res_cor, file.path(output_dir, "phbc_NAFLD_K11ALCOLIV_cor.rds"))
} else {
  cat("Cor version failed, trying nocor...\n")
}

# Also run nocor version (no sample_rep argument!)
cat("\n=== Step 3: pleiotropyh2_nocor_computing_single ===\n")
res_nocor <- tryCatch({
  pleiotropyh2_nocor_computing_single(
    G                     = 1,
    phenotype             = phenotype,
    h2_vector             = h2_vector,
    h2_vector_mat         = h2_vector_mat,
    Results_full_rg       = Results_full_rg,
    Results_full_rg_array = Results_full_rg_array
  )
}, error = function(e) {
  cat("ERROR (nocor):", conditionMessage(e), "\n")
  NULL
})

if (!is.null(res_nocor)) {
  cat("\n=== PHBC NOCOR SUCCESS! ===\n")
  cat("Target disease:", res_nocor$target_disease, "\n")
  cat("Selected aux:", res_nocor$selected_auxD, "\n")
  cat("h2pleio uncorrected:", res_nocor$h2pleio_uncorr,
      "(", round(res_nocor$percentage_h2pleio_uncorr * 100, 2), "%)\n")
  saveRDS(res_nocor, file.path(output_dir, "phbc_NAFLD_K11ALCOLIV_nocor.rds"))
}

cat("\n=== Done ===\n")
