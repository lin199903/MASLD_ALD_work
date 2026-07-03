##############################################################
# MASLD-ALD Study
# Script 10: GSE103580 �?ALD spectrum analysis + cross-dataset
#            direct MASLD vs ALD comparison (ComBat-corrected)
#
# GSE103580: 86 ALD samples spanning full spectrum:
#   - Alcoholic steatosis (early)
#   - Mild acute alcoholic hepatitis
#   - Alcoholic cirrhosis
#
# Strategy:
#   Part A: Confirm ALD-specific DEGs are consistent across ALD spectrum
#   Part B: Cross-dataset MASLD vs ALD comparison (ComBat batch correction)
##############################################################


library(GEOquery)
library(limma)
library(sva)        # for ComBat
library(dplyr)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(patchwork)

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"
tab_dir <- "MASLD_ALD/output/tables"

# ════════════════════════════════════════════════════════════
# 1. Download and process GSE103580
# ════════════════════════════════════════════════════════════
cat("══ Loading GSE103580 (ALD spectrum) ══\n")

cache_file <- file.path(out_dir, "GSE103580_results.rds")
cache_ok <- FALSE

if (file.exists(cache_file)) {
  cache_obj <- readRDS(cache_file)
  expr_cached <- NULL
  pd_cached <- NULL

  if ("expr103_gene" %in% names(cache_obj)) expr_cached <- as.matrix(cache_obj$expr103_gene)
  if ("expr_gene" %in% names(cache_obj)) expr_cached <- as.matrix(cache_obj$expr_gene)
  if ("pd103" %in% names(cache_obj)) pd_cached <- cache_obj$pd103
  if ("pd" %in% names(cache_obj)) pd_cached <- cache_obj$pd

  if (!is.null(expr_cached) && !is.null(pd_cached)) {
    expr103_gene <- expr_cached
    pd103 <- pd_cached
    cache_ok <- TRUE
    cat("Loaded GSE103580 from cache:", cache_file, "\n")
  }
}

if (!cache_ok) {
  gse103 <- tryCatch(
    getGEO("GSE103580", GSEMatrix = TRUE, getGPL = FALSE),
    error = function(e) {
      cat("ERROR:", e$message, "\n")
      NULL
    }
  )
  if (is.null(gse103)) stop("Could not load GSE103580")

  obj103 <- gse103[[1]]
  pd103 <- pData(obj103)
  expr103 <- exprs(obj103)

  cat("Dims:", dim(expr103), "\n")
  cat("Groups:\n")
  print(table(pd103$`disease status:ch1`))

  if (max(expr103, na.rm = TRUE) > 100) expr103 <- log2(expr103 + 1)
  expr103 <- normalizeBetweenArrays(expr103, method = "quantile")

  fdata103 <- fData(obj103)
  sym_col <- names(fdata103)[grep("symbol|gene.symbol|SYMBOL", names(fdata103), ignore.case = TRUE)][1]
  cat("Symbol column:", sym_col, "\n")

  if (!is.na(sym_col) && sym_col %in% colnames(fdata103)) {
    fdata103$SYMBOL <- as.character(fdata103[[sym_col]])
    fdata103$SYMBOL[fdata103$SYMBOL == "" | is.na(fdata103$SYMBOL)] <- NA
    fdata103$mean_exp <- rowMeans(expr103, na.rm = TRUE)
    fdata_ok <- fdata103[!is.na(fdata103$SYMBOL), ]
    fdata_ok <- fdata_ok[order(fdata_ok$mean_exp, decreasing = TRUE), ]
    fdata_ok <- fdata_ok[!duplicated(fdata_ok$SYMBOL), ]
    expr103_gene <- expr103[rownames(fdata_ok), , drop = FALSE]
    rownames(expr103_gene) <- fdata_ok$SYMBOL
  } else {
    map_file <- file.path(out_dir, "GPL13667_probe_map.csv")
    if (!file.exists(map_file)) {
      stop("No symbol column in GSE103580 and fallback map missing: ", map_file)
    }
    probe_map <- read.csv(map_file, stringsAsFactors = FALSE)
    probe_map <- probe_map[
      probe_map$probe %in% rownames(expr103) &
        !is.na(probe_map$SYMBOL) &
        probe_map$SYMBOL != "",
      ,
      drop = FALSE
    ]
    probe_map$mean_exp <- rowMeans(expr103[probe_map$probe, , drop = FALSE], na.rm = TRUE)
    probe_map <- probe_map[order(probe_map$mean_exp, decreasing = TRUE), ]
    probe_map <- probe_map[!duplicated(probe_map$SYMBOL), ]
    expr103_gene <- expr103[probe_map$probe, , drop = FALSE]
    rownames(expr103_gene) <- probe_map$SYMBOL
    cat("Using GPL13667 fallback map for gene symbols\n")
  }
}

if (!("ald_group" %in% colnames(pd103)) && ("disease status:ch1" %in% colnames(pd103))) {
  pd103$ald_group <- as.character(pd103$`disease status:ch1`)
}
pd103$ald_group <- as.character(pd103$ald_group)
pd103$ald_group[grepl("steatosis", pd103$ald_group, ignore.case = TRUE)] <- "ALD_Steatosis"
pd103$ald_group[grepl("hepatitis", pd103$ald_group, ignore.case = TRUE)] <- "ALD_AH"
pd103$ald_group[grepl("cirrhosis", pd103$ald_group, ignore.case = TRUE)] <- "ALD_Cirrhosis"
cat("Cleaned groups:\n")
print(table(pd103$ald_group))
cat("Unique genes in GSE103580:", nrow(expr103_gene), "\n")

# ════════════════════════════════════════════════════════════
# 2. Load primary DEG results
# ════════════════════════════════════════════════════════════
deg_res    <- readRDS(file.path(out_dir, "DEG_results.rds"))
ald_degs   <- deg_res$ald_only     # ALD-specific from GSE28619
masld_degs <- deg_res$masld_only   # MASLD-specific
shared     <- deg_res$shared

cat("\nPrimary DEGs: ALD-specific", length(ald_degs),
    "| MASLD-specific", length(masld_degs),
    "| Shared", length(shared), "\n")

# ════════════════════════════════════════════════════════════
# 3. Part A �?ALD-specific DEGs across ALD spectrum
#    Question: are ALD-specific DEGs (from AH) also dysregulated
#    in steatosis and cirrhosis, or are they AH-specific?
# ════════════════════════════════════════════════════════════
cat("\n══ Part A: ALD-specific DEGs across ALD spectrum ══\n")

run_ald_limma <- function(g1, g2, tag) {
  keep <- pd103$ald_group %in% c(g1, g2)
  mat  <- expr103_gene[, keep]
  grp  <- factor(pd103$ald_group[keep], levels=c(g1, g2))
  fit  <- lmFit(mat, model.matrix(~grp)) |> eBayes()
  tt   <- topTable(fit, coef=2, number=Inf, sort.by="p")
  tt$gene <- rownames(tt)
  tt$sig  <- tt$adj.P.Val < 0.05 & abs(tt$logFC) >= log2(1.2)
  tt$comparison <- tag
  cat(tag, "�?sig DEGs:", sum(tt$sig, na.rm=TRUE), "\n")
  tt
}

# Pairwise comparisons across ALD spectrum
# Use ALD_AH as baseline group (most similar to GSE28619)
tt_circ_ah    <- run_ald_limma("ALD_AH", "ALD_Cirrhosis", "Cirrhosis_vs_AH")
tt_steat_ah   <- run_ald_limma("ALD_AH", "ALD_Steatosis",  "Steatosis_vs_AH")
tt_circ_steat <- run_ald_limma("ALD_Steatosis", "ALD_Cirrhosis", "Cirrhosis_vs_Steatosis")

# For each ALD-specific DEG, check consistency in GSE103580
# Compute mean expression per ALD stage for ALD-specific genes
ald_genes_in_103 <- intersect(ald_degs, rownames(expr103_gene))
cat("\nALD-specific DEGs present in GSE103580:",
    length(ald_genes_in_103), "/", length(ald_degs), "\n")

# Mean expression by group for ALD-specific genes
stage_means <- lapply(c("ALD_Steatosis","ALD_AH","ALD_Cirrhosis"), function(grp) {
  idx <- pd103$ald_group == grp
  rowMeans(expr103_gene[ald_genes_in_103, idx, drop=FALSE])
})
names(stage_means) <- c("ALD_Steatosis","ALD_AH","ALD_Cirrhosis")
stage_mean_df <- as.data.frame(stage_means)

# Classify ALD-specific DEGs by expression pattern across spectrum
stage_mean_df$pattern <- apply(stage_mean_df, 1, function(x) {
  if (all(diff(x) > 0)) "Progressive_increase"
  else if (all(diff(x) < 0)) "Progressive_decrease"
  else if (x[2] > x[1] & x[2] > x[3]) "AH_peak"
  else if (x[3] > x[1] & x[3] > x[2]) "Cirrhosis_peak"
  else "Non_monotone"
})
cat("\nALD-specific DEG expression patterns across spectrum:\n")
print(table(stage_mean_df$pattern))

# Tryptophan pathway specifically
tryp_genes <- c("IDO1","IDO2","TDO2","KYNU","HAAO","ACMSD","AADAT","KMO","AFMID","QPRT")
tryp_in_103 <- stage_mean_df[intersect(tryp_genes, rownames(stage_mean_df)), ]
if (nrow(tryp_in_103) > 0) {
  cat("\nTryptophan genes across ALD spectrum:\n")
  tryp_print <- tryp_in_103
  num_cols <- c("ALD_Steatosis", "ALD_AH", "ALD_Cirrhosis")
  tryp_print[, num_cols] <- round(tryp_print[, num_cols, drop = FALSE], 3)
  print(tryp_print)
}

# Legacy dense heatmap retained as supplementary-style panel.
top_ald <- ald_genes_in_103[1:min(50, length(ald_genes_in_103))]
ann_col <- data.frame(Stage = pd103$ald_group, row.names = colnames(expr103_gene))
col_order <- order(pd103$ald_group)

pheatmap(
  expr103_gene[top_ald, col_order, drop = FALSE],
  annotation_col = ann_col[col_order, , drop = FALSE],
  show_colnames = FALSE,
  cluster_cols = FALSE,
  scale = "row",
  color = colorRampPalette(c("#2166AC", "white", "#D6604D"))(100),
  main = "ALD-specific DEGs across ALD spectrum (dense view)",
  filename = file.path(fig_dir, "Fig_ALD_Spectrum_Heatmap_Supp.pdf"),
  width = 9,
  height = 8
)
cat("Saved: Fig_ALD_Spectrum_Heatmap_Supp.pdf\n")

# Main figure: pattern architecture + representative trajectories.
pattern_levels <- c(
  "Progressive_increase",
  "AH_peak",
  "Cirrhosis_peak",
  "Progressive_decrease",
  "Non_monotone"
)

pattern_df <- as.data.frame(table(stage_mean_df$pattern), stringsAsFactors = FALSE)
names(pattern_df) <- c("pattern", "n")
pattern_df$pattern <- factor(pattern_df$pattern, levels = pattern_levels)
pattern_df$n <- as.integer(pattern_df$n)
pattern_df$pct <- if (sum(pattern_df$n) > 0) 100 * pattern_df$n / sum(pattern_df$n) else 0
pattern_df <- pattern_df[order(pattern_df$n, decreasing = TRUE), , drop = FALSE]
pattern_df$label <- paste0(pattern_df$n, " (", sprintf("%.1f", pattern_df$pct), "%)")
cat(
  "Fig9A label audit:",
  paste0(as.character(pattern_df$pattern), "=", sprintf("%.1f", pattern_df$pct), "%", collapse = "; "),
  "\n"
)

p_pattern <- ggplot(pattern_df, aes(x = reorder(as.character(pattern), n), y = pct)) +
  geom_col(fill = "#4C78A8", alpha = 0.9, width = 0.72) +
  geom_text(
    aes(label = .data$label),
    hjust = -0.05,
    size = 3
  ) +
  coord_flip(clip = "off") +
  labs(
    title = "A  ALD-specific DEG pattern classes across ALD spectrum",
    x = NULL,
    y = "Proportion of ALD-specific genes (%)"
  ) +
  theme_classic(base_size = 11) +
  theme(plot.margin = margin(5.5, 24, 5.5, 5.5))

stage_df <- stage_mean_df
stage_df$gene <- rownames(stage_df)
stage_df$dynamic_range <- apply(
  stage_df[, c("ALD_Steatosis", "ALD_AH", "ALD_Cirrhosis"), drop = FALSE],
  1,
  function(x) diff(range(x, na.rm = TRUE))
)

key_patterns <- c(
  "Progressive_increase",
  "AH_peak",
  "Cirrhosis_peak",
  "Progressive_decrease"
)

rep_genes <- unlist(lapply(key_patterns, function(pn) {
  sub <- stage_df[stage_df$pattern == pn, , drop = FALSE]
  if (nrow(sub) == 0) return(character(0))
  sub <- sub[order(sub$dynamic_range, decreasing = TRUE), , drop = FALSE]
  head(sub$gene, 2)
}), use.names = FALSE)

if (length(rep_genes) == 0) {
  rep_genes <- head(stage_df$gene[order(stage_df$dynamic_range, decreasing = TRUE)], 6)
}

rep_dat <- stage_df[stage_df$gene %in% rep_genes, c(
  "gene", "pattern", "ALD_Steatosis", "ALD_AH", "ALD_Cirrhosis"
)]

rep_long <- reshape(
  rep_dat,
  direction = "long",
  varying = c("ALD_Steatosis", "ALD_AH", "ALD_Cirrhosis"),
  v.names = "mean_expr",
  timevar = "stage",
  times = c("ALD_Steatosis", "ALD_AH", "ALD_Cirrhosis"),
  idvar = c("gene", "pattern")
)
rep_long <- as.data.frame(rep_long)
rownames(rep_long) <- NULL
rep_long$stage <- factor(rep_long$stage, levels = c("ALD_Steatosis", "ALD_AH", "ALD_Cirrhosis"))
rep_long$pattern <- factor(rep_long$pattern, levels = key_patterns)

end_labels <- rep_long %>% filter(stage == "ALD_Cirrhosis")

p_traj <- ggplot(rep_long, aes(x = stage, y = mean_expr, group = gene, color = gene)) +
  geom_line(linewidth = 0.8, alpha = 0.9) +
  geom_point(size = 1.8, alpha = 0.95) +
  geom_text(
    data = end_labels,
    aes(label = gene),
    hjust = -0.08,
    size = 2.6,
    show.legend = FALSE
  ) +
  facet_wrap(~ pattern, scales = "free_y", ncol = 2) +
  coord_cartesian(clip = "off") +
  labs(
    title = "B  Representative gene trajectories by pattern class",
    x = NULL,
    y = "Mean normalized expression"
  ) +
  theme_classic(base_size = 10.5) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 20, hjust = 1),
    plot.margin = margin(5.5, 30, 5.5, 5.5)
  )

fig_spectrum <- p_pattern / p_traj + patchwork::plot_layout(heights = c(1, 1.35))

ggsave(
  file.path(fig_dir, "Fig_ALD_Spectrum_Heatmap.pdf"),
  fig_spectrum,
  width = 10,
  height = 8.2
)
cat("Saved: Fig_ALD_Spectrum_Heatmap.pdf (pattern-summary main figure)\n")

# ════════════════════════════════════════════════════════════
# 4. Part B �?Cross-dataset MASLD vs ALD (ComBat)
#    Combine GSE135251 (MASLD RNA-seq) + GSE103580 (ALD microarray)
#    using ComBat to remove batch effects on common genes
# ════════════════════════════════════════════════════════════
cat("\n══ Part B: Cross-dataset MASLD vs ALD (ComBat) ══\n")

obj135_file <- file.path(out_dir, "GSE135251_processed.rds")
if (!file.exists(obj135_file)) {
  obj135_file <- file.path(out_dir, "GSE135251_MASLD_prepared.rds")
}
if (!file.exists(obj135_file)) {
  stop("Missing MASLD processed file for Part B cross-dataset analysis")
}
obj135 <- readRDS(obj135_file)
expr135 <- as.matrix(obj135$expr)
pd135   <- obj135$pdata
pd135$disease <- ifelse(tolower(pd135$analysis_group)=="control",
                         "Control", "MASLD")

# Common genes
common_genes <- intersect(rownames(expr135), rownames(expr103_gene))
cat("Common genes between datasets:", length(common_genes), "\n")

# Only keep MASLD disease + all ALD groups
keep135 <- pd135$disease %in% c("Control","MASLD")
keep103 <- rep(TRUE, ncol(expr103_gene))

expr135_sub <- expr135[common_genes, keep135]
expr103_sub <- expr103_gene[common_genes, keep103]

# Combine
combined_expr <- cbind(expr135_sub, expr103_sub)
batch_vec     <- c(rep(1, ncol(expr135_sub)),
                   rep(2, ncol(expr103_sub)))
disease_vec   <- c(pd135$disease[keep135],
                   rep("ALD", ncol(expr103_sub)))

cat("Combined matrix:", dim(combined_expr), "\n")
cat("Disease groups:\n"); print(table(disease_vec))
cat("Batches:\n"); print(table(batch_vec))

# ComBat batch correction
# Preserve disease signal (mod matrix)
mod_mat <- model.matrix(~ factor(disease_vec))

combat_expr <- tryCatch({
  ComBat(
    dat   = combined_expr,
    batch = batch_vec,
    mod   = mod_mat,
    par.prior = TRUE,
    prior.plots = FALSE
  )
}, error = function(e) {
  cat("ComBat error:", e$message, "\n")
  cat("Proceeding without batch correction (limma blocking)\n")
  NULL
})

if (!is.null(combat_expr)) {
  cat("ComBat correction applied\n")
  expr_for_de <- combat_expr
  design_direct <- model.matrix(~ factor(disease_vec,
                                          levels = c("Control","MASLD","ALD")))
} else {
  # Fallback: use limma with batch as blocking factor
  expr_for_de   <- combined_expr
  design_direct <- model.matrix(~ factor(batch_vec) +
                                  factor(disease_vec, levels=c("Control","MASLD","ALD")))
}

# Direct MASLD vs ALD comparison
disease_f <- factor(disease_vec, levels=c("Control","MASLD","ALD"))
design_mv <- model.matrix(~ disease_f)
if (!is.null(combat_expr)) {
  fit_mv <- lmFit(expr_for_de, design_mv) |> eBayes()
} else {
  block_var <- factor(batch_vec)
  corfit    <- duplicateCorrelation(expr_for_de,
                                     model.matrix(~disease_f),
                                     block=block_var)
  fit_mv    <- lmFit(expr_for_de, model.matrix(~disease_f),
                      block=block_var,
                      correlation=corfit$consensus) |> eBayes()
}

# Contrasts: MASLD vs Control, ALD vs Control, ALD vs MASLD
cont_mat <- makeContrasts(
  MASLD_vs_Ctrl = disease_fMASLD,
  ALD_vs_Ctrl   = disease_fALD,
  levels = design_mv
)

tt_mv_masld <- topTable(fit_mv, coef="disease_fMASLD", number=Inf, sort.by="p")
tt_mv_ald   <- topTable(fit_mv, coef="disease_fALD",   number=Inf, sort.by="p")
tt_mv_masld$gene <- rownames(tt_mv_masld)
tt_mv_ald$gene   <- rownames(tt_mv_ald)
tt_mv_masld$sig  <- tt_mv_masld$adj.P.Val<0.05 & abs(tt_mv_masld$logFC)>=log2(1.2)
tt_mv_ald$sig    <- tt_mv_ald$adj.P.Val<0.05   & abs(tt_mv_ald$logFC)>=log2(1.2)

cat("\nCross-dataset MASLD vs Control: DEGs =", sum(tt_mv_masld$sig, na.rm=TRUE), "\n")
cat("Cross-dataset ALD vs Control:   DEGs =", sum(tt_mv_ald$sig, na.rm=TRUE), "\n")

# How do cross-dataset results align with primary results?
primary_masld_up <- deg_res$shared_fc$gene[deg_res$shared_fc$logFC_MASLD > 0]
cross_masld_up   <- tt_mv_masld$gene[tt_mv_masld$sig & tt_mv_masld$logFC > 0]
overlap_up <- length(intersect(primary_masld_up, cross_masld_up))
cat("\nPrimary MASLD-up �?Cross-dataset MASLD-up:", overlap_up,
    "/", length(primary_masld_up), "\n")

# ════════════════════════════════════════════════════════════
# 5. Replication summary table for manuscript
# ════════════════════════════════════════════════════════════
replication_summary <- data.frame(
  finding = c(
    "ALD-specific DEGs present in GSE103580",
    "ALD-specific DEGs �?progressive pattern across spectrum",
    "ALD-specific DEGs �?AH-peak pattern",
    "Tryptophan genes detectable in GSE103580",
    "Cross-dataset MASLD DEGs (ComBat)",
    "Cross-dataset ALD DEGs (ComBat)"
  ),
  value = c(
    paste0(length(ald_genes_in_103), "/", length(ald_degs)),
    sum(stage_mean_df$pattern == "Progressive_increase", na.rm=TRUE),
    sum(stage_mean_df$pattern == "AH_peak", na.rm=TRUE),
    nrow(tryp_in_103),
    sum(tt_mv_masld$sig, na.rm=TRUE),
    sum(tt_mv_ald$sig,   na.rm=TRUE)
  )
)
cat("\nReplication summary:\n"); print(replication_summary)

# ════════════════════════════════════════════════════════════
# 6. Save
# ════════════════════════════════════════════════════════════
saveRDS(list(
  expr103_gene   = expr103_gene,
  pd103          = pd103,
  tt_circ_ah     = tt_circ_ah,
  tt_steat_ah    = tt_steat_ah,
  stage_mean_df  = stage_mean_df,
  tt_mv_masld    = tt_mv_masld,
  tt_mv_ald      = tt_mv_ald,
  combat_applied = !is.null(combat_expr)
), file.path(out_dir, "GSE103580_results.rds"))

write.csv(stage_mean_df,
          file.path(tab_dir, "ALD_spectrum_DEG_patterns.csv"))
write.csv(replication_summary,
          file.path(tab_dir, "GSE103580_replication_summary.csv"),
          row.names=FALSE)
write.csv(tt_mv_masld,
          file.path(tab_dir, "CrossDataset_MASLD_vs_Control.csv"),
          row.names=FALSE)
write.csv(tt_mv_ald,
          file.path(tab_dir, "CrossDataset_ALD_vs_Control.csv"),
          row.names=FALSE)

cat("\n�?Script 10 complete.\n")
