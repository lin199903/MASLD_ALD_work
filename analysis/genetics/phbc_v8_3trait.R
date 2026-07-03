# PHBC v8: Progressive 3-trait — NAFLD + K11_ALCOLIV + AlcoholConsumption_MLC
suppressPackageStartupMessages({
  library(pleioh2g)
  library(data.table)
})
options(warn = 1)
if (.Platform$OS.type == "windows") memory.limit(16000)

base_dir <- Sys.getenv("PHBC_BASE_DIR", unset = "")
if (!nzchar(base_dir)) stop("Set PHBC_BASE_DIR before running this script.")
sumstats_dir <- file.path(base_dir, "munged")
ld_path      <- file.path(base_dir, "ld_ref", "LDscore")
wld_path     <- file.path(base_dir, "ld_ref", "1000G_Phase3_weights_hm3_no_MHC")
hmp3_file    <- file.path(base_dir, "ld_ref", "w_hm3.snplist")
output_dir   <- file.path(base_dir, "results")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

phenotype <- c("NAFLD", "K11_ALCOLIV", "AlcoholConsumption_MLC")
sample_prev     <- c(0.0155, 0.0073, NA)
population_prev <- c(0.25, 0.01, NA)

cat("=== PHBC v8: NAFLD + K11_ALCOLIV + AlcoholConsumption_MLC (n_block=25) ===\n\n")

munged <- setNames(lapply(phenotype, function(p) {
  cat("Loading", p, "...\n")
  fread(file.path(sumstats_dir, paste0(p, ".sumstats.gz")))
}), phenotype)

# Step 1: JK
cache_file <- file.path(output_dir, "G_jk_NAFLD_ALC_K11ALCOLIV.rds")
if (file.exists(cache_file)) {
  cat("\nLoading cached G_jk...\n")
  G_jk <- readRDS(cache_file)
} else {
  gc(reset = TRUE)
  G_jk <- Cal_rg_h2g_jk_alltraits(
    n_block = 25, hmp3 = hmp3_file,
    phenotype = phenotype, munged_sumstats = munged,
    ld_path = ld_path, wld_path = wld_path,
    sample_prev = sample_prev, population_prev = population_prev
  )
  saveRDS(G_jk, cache_file)
}

cat("\nObserved h2:\n")
print(round(colMeans(G_jk$h2array), 6))

rg_mean <- apply(G_jk$rgarray, c(1,2), mean)
cat("\nrg matrix:\n")
print(round(rg_mean, 4))

# Step 2: PHBC
cat("\n=== pleiotropyh2_cor_computing_single (sample_rep=200) ===\n")

h2_vector     <- colMeans(G_jk$h2array)
h2_vector_mat <- G_jk$h2array
Results_full_rg       <- apply(G_jk$rgarray, c(1,2), mean)
Results_full_rg_array <- G_jk$rgarray

gc(reset = TRUE)

res_cor <- pleiotropyh2_cor_computing_single(
  G = 1, phenotype = phenotype,
  h2_vector = h2_vector, h2_vector_mat = h2_vector_mat,
  Results_full_rg = Results_full_rg, Results_full_rg_array = Results_full_rg_array,
  sample_rep = 200
)

cat("\n=== 3-TRAIT PHBC ===\n")
cat("Target:", res_cor$target_disease, "\n")
cat("Target h2:", res_cor$target_disease_h2_est, "\n")
cat("Selected aux:", res_cor$selected_auxD, "\n")
cat("h2pleio CORRECTED:", round(res_cor$percentage_h2pleio_corr * 100, 2), "%\n")
cat("Corrected Z:", res_cor$percentage_h2pleio_corr_Z, "\n")

saveRDS(res_cor, file.path(output_dir, "phbc_3trait_cor.rds"))
cat("Done.\n")
