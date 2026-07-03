# PHBC Config B: Low-dimensional metabolic anchor sensitivity
# 4×3-trait: NAFLD + K11_ALCOLIV + one metabolic anchor each
# Goal: test whether K11_ALCOLIV signal survives metabolic adjustment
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

# Pre-load all sumstats once
all_pheno <- c("NAFLD", "K11_ALCOLIV", "T2D", "BMI", "Hypertension", "CAD")
all_sumstats <- setNames(lapply(all_pheno, function(p) {
  cat("Loading", p, "...\n")
  fread(file.path(sumstats_dir, paste0(p, ".sumstats.gz")))
}), all_pheno)

# Prevalence lookup
prev <- data.frame(
  pheno = c("NAFLD","K11_ALCOLIV","T2D","BMI","Hypertension","CAD"),
  sp    = c(0.0155, 0.0073, 0.152, NA, 0.296, 0.109),
  pp    = c(0.25,   0.01,   0.10,  NA, 0.30,  0.05),
  stringsAsFactors = FALSE
)
rownames(prev) <- prev$pheno

# Configurations
configs <- list(
  list(name="T2D",   pheno=c("NAFLD","K11_ALCOLIV","T2D")),
  list(name="BMI",   pheno=c("NAFLD","K11_ALCOLIV","BMI")),
  list(name="HTN",   pheno=c("NAFLD","K11_ALCOLIV","Hypertension")),
  list(name="CAD",   pheno=c("NAFLD","K11_ALCOLIV","CAD"))
)

results <- list()

for (cfg in configs) {
  cat("\n", paste(rep("=", 60), collapse=""), "\n")
  cat("Config:", cfg$name, "| traits:", paste(cfg$pheno, collapse=" + "), "\n")

  p <- cfg$pheno
  sp <- prev[p, "sp"]
  pp <- prev[p, "pp"]

  munged <- all_sumstats[p]

  # Step 1: JK (n_block=25, safe for 3 traits)
  G_jk <- Cal_rg_h2g_jk_alltraits(
    n_block = 25, hmp3 = hmp3_file,
    phenotype = p, munged_sumstats = munged,
    ld_path = ld_path, wld_path = wld_path,
    sample_prev = sp, population_prev = pp
  )

  h2_vec  <- colMeans(G_jk$h2array)
  rg_full <- apply(G_jk$rgarray, c(1,2), mean)
  cat("h2:", paste(round(h2_vec, 6), collapse=", "), "\n")
  cat("rg NAFLD-K11_ALCOLIV:", round(rg_full[1,2], 4),
      "NAFLD-", cfg$name, ":", round(rg_full[1,3], 4), "\n")

  # Step 2: PHBC cor
  res <- pleiotropyh2_cor_computing_single(
    G = 1, phenotype = p,
    h2_vector = h2_vec, h2_vector_mat = G_jk$h2array,
    Results_full_rg = rg_full, Results_full_rg_array = G_jk$rgarray,
    sample_rep = 200
  )

  cat("h2pleio CORRECTED:", round(res$percentage_h2pleio_corr * 100, 2),
      "% | Z:", round(res$percentage_h2pleio_corr_Z, 2),
      "| weight:", res$corrected_weight, "\n")

  results[[cfg$name]] <- res
  saveRDS(res, file.path(output_dir, paste0("phbc_3trait_", cfg$name, "_cor.rds")))
  gc(reset = TRUE)
}

# ── Summary table ──
cat("\n", paste(rep("=", 60), collapse=""), "\n")
cat("SUMMARY: Metabolic Anchor Sensitivity\n")
cat(sprintf("%-20s %12s %12s %8s %8s\n",
            "Config", "h2pleio_corr%", "Z", "Weight", "rg_metabolic"))
cat(strrep("-", 70), "\n")
for (nm in names(results)) {
  res <- results[[nm]]
  # Extract NAFLD-metabolic rg
  rg_meta <- NA  # We'll compute from the rg matrix
  cat(sprintf("%-20s %12.2f %12.2f %8.3f %8s\n",
    nm,
    res$percentage_h2pleio_corr * 100,
    res$percentage_h2pleio_corr_Z,
    res$corrected_weight,
    ifelse(is.na(rg_meta), "--", round(rg_meta, 4))
  ))
}

# Reference: 2-trait baseline (from v5)
cat("\nReference 2-trait: NAFLD+K11_ALCOLIV = 44.40%, Z=2.73\n")

cat("\nDone.\n")
