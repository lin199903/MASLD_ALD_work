##############################################################
# Supplementary: Normalization robustness of brown module
# preservation — V4.
#
# KEY FIX: Works directly on WGCNA datExpr matrices (already
# gene-symbol-synchronised with 577 common genes). Does NOT
# go back to raw/prepared data files, avoiding gene-name
# mismatch between HGNC symbols and probe IDs.
#
# Regimes:
#   A_original: MASLD log2 + ALD QN     (original pipeline)
#   B_masld_QN: MASLD QN  + ALD QN      (MASLD side change)
#   C_ald_rank: MASLD log2 + ALD rankIT (undo ALD QN via rankIT)
#   D_both_alt: MASLD QN  + ALD rankIT  (both alternative)
#
# Also: 500-permutation sensitivity check
##############################################################

library(WGCNA)
library(limma)

enableWGCNAThreads(nThreads = 4)

out_dir  <- "MASLD_ALD/output/data"
tbl_dir  <- "MASLD_ALD/output/tables"
dir.create(tbl_dir, showWarnings = FALSE, recursive = TRUE)

set.seed(42)

# ════════════════════════════════════════════════════════════
# 1. Load WGCNA datExpr (gene symbols, samples × genes)
# ════════════════════════════════════════════════════════════
wgcna_masld <- readRDS(file.path(out_dir, "WGCNA_MASLD.rds"))
wgcna_ald   <- readRDS(file.path(out_dir, "WGCNA_ALD.rds"))

datExpr_masld <- wgcna_masld$datExpr   # 216 samples × 5000 genes
datExpr_ald   <- wgcna_ald$datExpr     # 22  samples × 5000 genes

# Brown module from original MASLD WGCNA
module_colors_orig <- wgcna_masld$gene_colors  # named vector

# Intersect to common genes (already gene-symbol aligned)
common_genes <- intersect(colnames(datExpr_masld), colnames(datExpr_ald))
cat("Common genes between WGCNA datExpr:", length(common_genes), "\n")

masld_all <- datExpr_masld[, common_genes]   # 216 × 577
ald_all   <- datExpr_ald[, common_genes]     # 22  × 577

mod_colors <- module_colors_orig[common_genes]
brown_n <- sum(mod_colors == "brown")
cat("Brown module genes in common set:", brown_n, "\n")
cat("All modules present:", paste(sort(unique(mod_colors)), collapse=", "), "\n")

# ════════════════════════════════════════════════════════════
# 2. Build alternative normalization versions
# ════════════════════════════════════════════════════════════

# MASLD: original is log2(counts+1).
# MASLD QN: apply quantile normalization + re-log
masld_t <- t(masld_all)                     # genes × samples
masld_qn <- normalizeBetweenArrays(masld_t, method = "quantile")
masld_qn_log <- t(log2(masld_qn + 1))       # back to samples × genes
colnames(masld_qn_log) <- colnames(masld_all)

# ALD: original is quantile-normalised microarray (already log-scale).
# ALD rankIT: rank-based inverse normal transform to undo QN structure.
ald_rank <- apply(ald_all, 2, rank)
ald_rankIT <- qnorm((ald_rank - 0.5) / nrow(ald_all))  # samples × genes
colnames(ald_rankIT) <- colnames(ald_all)

cat("\nData ranges:\n")
cat("  MASLD log2:   ", sprintf("%.2f - %.2f", min(masld_all), max(masld_all)), "\n")
cat("  MASLD QN:     ", sprintf("%.2f - %.2f", min(masld_qn_log), max(masld_qn_log)), "\n")
cat("  ALD QN:       ", sprintf("%.2f - %.2f", min(ald_all), max(ald_all)), "\n")
cat("  ALD rankIT:   ", sprintf("%.2f - %.2f", min(ald_rankIT), max(ald_rankIT)), "\n")

# ════════════════════════════════════════════════════════════
# 3. Run modulePreservation for each regime
# ════════════════════════════════════════════════════════════

run_pres <- function(dat_masld, dat_ald, label) {
  cat("\n═══", label, "═══\n")
  cat("  MASLD dim:", nrow(dat_masld), "x", ncol(dat_masld), "\n")
  cat("  ALD dim:  ", nrow(dat_ald),   "x", ncol(dat_ald),   "\n")

  mp <- modulePreservation(
    multiData = list(
      MASLD = list(data = as.data.frame(dat_masld)),
      ALD   = list(data = as.data.frame(dat_ald))
    ),
    multiColor        = list(MASLD = mod_colors),
    dataIsExpr        = TRUE,
    referenceNetworks = 1,
    testNetworks      = 2,
    nPermutations     = 200,
    randomSeed        = 42,
    verbose           = 0
  )

  # Navigate to Z summary table
  z_all <- mp$preservation$Z
  ref_list <- z_all$ref.MASLD
  z_tab <- ref_list$inColumnsAlsoPresentIn.ALD

  cat("  Z table columns:", paste(colnames(z_tab), collapse=", "), "\n")
  cat("  Z table rows (modules):", paste(rownames(z_tab), collapse=", "), "\n")

  # Find Zsummary column
  zsum_col <- grep("Zsummary", colnames(z_tab), value = TRUE)[1]
  if (is.na(zsum_col) || length(zsum_col) == 0) {
    zsum_col <- colnames(z_tab)[ncol(z_tab)]
  }
  cat("  Using Zsummary column:", zsum_col, "\n")

  # Build result data.frame
  z_vals <- as.numeric(z_tab[, zsum_col])
  names(z_vals) <- rownames(z_tab)

  # Remove gold and grey
  keep <- !(names(z_vals) %in% c("gold", "grey"))
  z_vals <- z_vals[keep]

  # Sort by Zsummary descending
  z_vals <- sort(z_vals, decreasing = TRUE)

  brown_z <- z_vals["brown"]
  brown_rank <- which(names(z_vals) == "brown")
  n_mods <- length(z_vals)

  cat("  Brown Z-summary:", sprintf("%.4f", brown_z),
      "| Brown rank:", brown_rank, "/", n_mods, "\n")
  if (brown_rank == 1) {
    cat("  >> BROWN IS TOP-PRESERVED <<\n")
  } else {
    cat("  Top module:", names(z_vals)[1], "(Z =", sprintf("%.4f", z_vals[1]), ")\n")
    cat("  Brown delta from top:", sprintf("%.4f", z_vals[1] - brown_z), "\n")
  }

  data.frame(
    module     = names(z_vals),
    Zsummary   = round(z_vals, 4),
    regime     = label,
    stringsAsFactors = FALSE
  )
}

# Run all four regimes
res_A <- run_pres(masld_all,    ald_all,    "A_original")
res_B <- run_pres(masld_qn_log, ald_all,    "B_masld_QN")
res_C <- run_pres(masld_all,    ald_rankIT, "C_ald_rankIT")
res_D <- run_pres(masld_qn_log, ald_rankIT, "D_both_alt")

# ════════════════════════════════════════════════════════════
# 4. Summary table
# ════════════════════════════════════════════════════════════

cat("\n")
cat("════════════════════════════════════════════\n")
cat("  NORMALIZATION ROBUSTNESS SUMMARY\n")
cat("════════════════════════════════════════════\n\n")

all_res <- rbind(res_A, res_B, res_C, res_D)
brown_all <- all_res[all_res$module == "brown", ]

# Top-preserved module per regime
top_modules <- sapply(list(res_A, res_B, res_C, res_D), function(r) {
  paste0(r$module[1], " (Z=", sprintf("%.3f", r$Zsummary[1]), ")")
})

summary_wide <- data.frame(
  regime      = c("A_original", "B_masld_QN", "C_ald_rankIT", "D_both_alt"),
  MASLD_norm  = c("log2",       "quantile",    "log2",          "quantile"),
  ALD_norm    = c("quantile",   "quantile",    "rankIT",        "rankIT"),
  description = c(
    "Original pipeline",
    "MASLD quantile-normalised",
    "ALD rank-inverse-normal (undo QN)",
    "Both alternative transformations"),
  brown_Z     = brown_all$Zsummary,
  brown_rank  = paste0(sapply(list(res_A, res_B, res_C, res_D),
                               function(r) which(r$module == "brown")),
                        "/", sapply(list(res_A, res_B, res_C, res_D), nrow)),
  top_module  = top_modules,
  stringsAsFactors = FALSE
)

print(summary_wide, row.names = FALSE)

# Stability metrics
z_range <- diff(range(brown_all$Zsummary))
z_cv    <- sd(brown_all$Zsummary) / mean(brown_all$Zsummary) * 100
always_top1 <- all(summary_wide$brown_rank == paste0("1/", sapply(list(res_A, res_B, res_C, res_D), nrow)))

cat("\nStability metrics:\n")
cat(sprintf("  Z-summary range: %.4f (%.4f – %.4f)\n", z_range, min(brown_all$Zsummary), max(brown_all$Zsummary)))
cat(sprintf("  Z-summary CV:    %.1f%%\n", z_cv))
cat(sprintf("  Always #1 rank:  %s\n", ifelse(always_top1, "YES", "NO")))

write.csv(summary_wide,
          file.path(tbl_dir, "normalization_robustness_v4_summary.csv"),
          row.names = FALSE)

# ════════════════════════════════════════════════════════════
# 5. Save all results
# ════════════════════════════════════════════════════════════
saveRDS(
  list(A = res_A, B = res_B, C = res_C, D = res_D,
       summary = summary_wide),
  file.path(out_dir, "norm_robustness_preservation_v4.rds")
)

# ════════════════════════════════════════════════════════════
# 6. 500-permutation sensitivity check
# ════════════════════════════════════════════════════════════
cat("\n═══ 500-permutation sensitivity (original regime) ═══\n")

mp500 <- modulePreservation(
  multiData = list(
    MASLD = list(data = as.data.frame(masld_all)),
    ALD   = list(data = as.data.frame(ald_all))
  ),
  multiColor        = list(MASLD = mod_colors),
  dataIsExpr        = TRUE,
  referenceNetworks = 1,
  testNetworks      = 2,
  nPermutations     = 500,
  randomSeed        = 42,
  verbose           = 0
)

z500_all <- mp500$preservation$Z$ref.MASLD$inColumnsAlsoPresentIn.ALD
z500_col <- grep("Zsummary", colnames(z500_all), value = TRUE)[1]
if (is.na(z500_col) || length(z500_col) == 0) {
  z500_col <- colnames(z500_all)[ncol(z500_all)]
}

# Load 200-perm result
mp200 <- readRDS(file.path(out_dir, "module_preservation.rds"))
z200_all <- mp200$preservation$Z$ref.MASLD$inColumnsAlsoPresentIn.ALD
z200_col <- grep("Zsummary", colnames(z200_all), value = TRUE)[1]
if (is.na(z200_col) || length(z200_col) == 0) {
  z200_col <- colnames(z200_all)[ncol(z200_all)]
}

common_mods <- intersect(rownames(z200_all), rownames(z500_all))
perm_cmp <- data.frame(
  module = common_mods,
  Z_200  = round(as.numeric(z200_all[common_mods, z200_col]), 4),
  Z_500  = round(as.numeric(z500_all[common_mods, z500_col]), 4),
  stringsAsFactors = FALSE
)
keep_mods <- !(perm_cmp$module %in% c("gold", "grey"))
perm_cmp <- perm_cmp[keep_mods, , drop = FALSE]
perm_cmp$delta <- round(perm_cmp$Z_500 - perm_cmp$Z_200, 4)
perm_cmp <- perm_cmp[order(perm_cmp$Z_500, decreasing = TRUE), , drop = FALSE]
rownames(perm_cmp) <- NULL

cat("\nPermutation sensitivity (200 vs 500):\n")
print(perm_cmp)

cat(sprintf("\nMax |delta| across modules: %.4f\n", max(abs(perm_cmp$delta), na.rm = TRUE)))

write.csv(perm_cmp,
          file.path(tbl_dir, "permutation_sensitivity_v4_200vs500.csv"),
          row.names = FALSE)

# Save permutation results
saveRDS(perm_cmp, file.path(out_dir, "permutation_sensitivity_v4.rds"))

cat("\n=== DONE ===\n")
