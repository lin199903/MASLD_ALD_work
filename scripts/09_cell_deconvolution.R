##############################################################
# MASLD-ALD Study
# Script 09: Cell-type deconvolution via GSVA/ssGSEA
##############################################################


suppressMessages({
  library(GSVA)
  library(limma)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(pheatmap)
  library(patchwork)
})

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"
tab_dir <- "MASLD_ALD/output/tables"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

liver_sigs <- list(
  Hepatocytes = c(
    "ALB", "APOA1", "APOB", "CYP3A4", "HNF4A", "TTR", "F9", "BCHE",
    "CYP2E1", "CYP1A2", "SERPINA1", "HP", "GC", "FGB", "FGA"
  ),
  Kupffer_Macrophages = c(
    "CD68", "VSIG4", "MARCO", "TIMD4", "CLEC4F", "CD163", "TYROBP",
    "FCGR1A", "C1QA", "C1QB", "C1QC", "MSR1", "MRC1"
  ),
  HSC_Myofibroblasts = c(
    "ACTA2", "COL1A1", "COL1A2", "PDGFRA", "PDGFRB", "THY1", "LRAT",
    "RELN", "VIM", "TIMP1", "TGFB1", "LTBP2"
  ),
  Cholangiocytes = c(
    "KRT7", "KRT19", "EPCAM", "SOX9", "CFTR", "SLC4A2",
    "ANXA4", "GJB1", "SPP1", "TFF1"
  ),
  LSEC_Endothelial = c(
    "PECAM1", "VWF", "CLEC4M", "LYVE1", "STAB1", "FCN3",
    "CLEC1B", "CLEC4G", "AQP1", "ICAM1"
  ),
  NK_T_cells = c(
    "CD3E", "CD8A", "CD4", "GNLY", "NKG7", "GZMB", "PRF1",
    "CD247", "TRAC", "KLRB1"
  ),
  B_cells = c(
    "CD19", "MS4A1", "CD79A", "IGHM", "CD22", "BANK1"
  ),
  Neutrophils = c(
    "FCGR3B", "CSF3R", "CXCR2", "S100A8", "S100A9", "MPO", "ELANE"
  )
)

cat("Cell-type signatures loaded:\n")
print(sapply(liver_sigs, length))

run_gsva <- function(expr_matrix, label) {
  cat("\nRunning GSVA on", label, "\n")
  cat("Expression dims:", dim(expr_matrix), "\n")
  sig_genes <- unique(unlist(liver_sigs))
  present <- intersect(sig_genes, rownames(expr_matrix))
  cat("Signature genes present:", length(present), "/", length(sig_genes), "\n")

  tryCatch(
    {
      # GSVA >= 1.50
      param <- ssgseaParam(expr_matrix, liver_sigs, normalize = TRUE)
      gsva(param)
    },
    error = function(e) {
      # Legacy API fallback
      gsva(expr_matrix, liver_sigs, method = "ssgsea", ssgsea.norm = TRUE, verbose = FALSE)
    }
  )
}

test_cell_scores <- function(gsva_mat, pdata, group_col, ctrl_label, disease_label, label) {
  grp <- as.character(pdata[[group_col]])
  keep <- grp %in% c(ctrl_label, disease_label)
  mat <- gsva_mat[, keep, drop = FALSE]
  grp <- factor(grp[keep], levels = c(ctrl_label, disease_label))
  design <- model.matrix(~grp)
  fit <- lmFit(mat, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "p")
  tt$cell_type <- rownames(tt)
  tt$comparison <- label
  tt
}

mean_score <- function(gsva_mat, pdata, group_col, disease_label) {
  grp <- as.character(pdata[[group_col]])
  keep <- grp %in% disease_label
  rowMeans(gsva_mat[, keep, drop = FALSE], na.rm = TRUE)
}

find_group_column <- function(pd) {
  candidates <- names(pd)[grep("group|disease|condition|liver", names(pd), ignore.case = TRUE)]
  if (length(candidates) == 0) return(NULL)
  candidates[1]
}

# Load processed data
gse135_file <- file.path(out_dir, "GSE135251_processed.rds")
if (!file.exists(gse135_file)) {
  gse135_file <- file.path(out_dir, "GSE135251_MASLD_prepared.rds")
}
if (!file.exists(gse135_file)) {
  stop("Missing MASLD processed file: GSE135251_processed.rds / GSE135251_MASLD_prepared.rds")
}
obj135 <- readRDS(gse135_file)
obj28 <- readRDS(file.path(out_dir, "GSE28619_processed.rds"))
obj143 <- readRDS(file.path(out_dir, "GSE143318_processed.rds"))

expr135 <- as.matrix(obj135$expr)
expr28 <- as.matrix(obj28$expr)
expr143 <- as.matrix(obj143$expr)

cat("GSE135251 dims:", dim(expr135), "\n")
cat("GSE28619 dims:", dim(expr28), "\n")
cat("GSE143318 dims:", dim(expr143), "\n")

gsva135 <- run_gsva(expr135, "GSE135251 (MASLD)")
gsva28 <- run_gsva(expr28, "GSE28619 (AH-dominant ALD)")
gsva143 <- run_gsva(expr143, "GSE143318 (ALD validation)")

# Differential cell scores: MASLD vs control
pd135 <- obj135$pdata
pd135$group_bin <- ifelse(tolower(pd135$analysis_group) == "control", "Control", "MASLD")
scores135 <- test_cell_scores(gsva135, pd135, "group_bin", "Control", "MASLD", "MASLD_vs_Control")

cat("\nMASLD cell-score shifts (FDR<0.05):", sum(scores135$adj.P.Val < 0.05, na.rm = TRUE), "\n")
print(scores135[, c("cell_type", "logFC", "adj.P.Val")])

# Differential cell scores: AH-dominant ALD vs control
pd28 <- obj28$pdata
gcol28 <- find_group_column(pd28)
if (is.null(gcol28)) stop("Unable to identify a group column in GSE28619 metadata")
grp_vals <- unique(as.character(pd28[[gcol28]]))
ctrl28 <- grp_vals[grep("control|normal|healthy", grp_vals, ignore.case = TRUE)][1]
ah28 <- grp_vals[grep("hepat|alcohol|AH|disease", grp_vals, ignore.case = TRUE)][1]
if (is.na(ctrl28) || is.na(ah28)) {
  stop("Unable to infer control/disease labels in GSE28619 metadata")
}
scores28 <- test_cell_scores(gsva28, pd28, gcol28, ctrl28, ah28, "ALD_AH_vs_Control")

cat("\nAH-dominant ALD cell-score shifts (FDR<0.05):", sum(scores28$adj.P.Val < 0.05, na.rm = TRUE), "\n")
print(scores28[, c("cell_type", "logFC", "adj.P.Val")])

# Cross-disease comparison in disease-control delta space
scores_masld <- mean_score(gsva135, pd135, "group_bin", "MASLD")
scores_ald <- mean_score(gsva28, pd28, gcol28, ah28)
scores_ctrl_masld <- mean_score(gsva135, pd135, "group_bin", "Control")
scores_ctrl_ald <- mean_score(gsva28, pd28, gcol28, ctrl28)

delta_masld <- scores_masld - scores_ctrl_masld
delta_ald <- scores_ald - scores_ctrl_ald

compare_df <- data.frame(
  cell_type = names(delta_masld),
  delta_MASLD = as.numeric(delta_masld),
  delta_ALD = as.numeric(delta_ald[names(delta_masld)]),
  stringsAsFactors = FALSE
) %>%
  pivot_longer(
    cols = c(delta_MASLD, delta_ALD),
    names_to = "disease",
    values_to = "delta_score"
  ) %>%
  mutate(disease = sub("delta_", "", disease))

cat("\nCross-disease delta scores:\n")
print(compare_df %>% pivot_wider(names_from = disease, values_from = delta_score))

##############################################################
# Figures
##############################################################

# Fig A: grouped bar chart of disease-control deltas
p_bar <- ggplot(
  compare_df,
  aes(x = reorder(cell_type, delta_score), y = delta_score, fill = disease)
) +
  geom_col(position = "dodge", alpha = 0.85) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c(MASLD = "#2166AC", ALD = "#D6604D")) +
  coord_flip() +
  labs(
    title = "Cell-type enrichment shifts (disease - control)",
    x = NULL,
    y = "Delta ssGSEA score",
    fill = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "top")

ggsave(file.path(fig_dir, "Fig_CellDeconv_BarChart.pdf"), p_bar, width = 7, height = 5)
cat("Saved: Fig_CellDeconv_BarChart.pdf\n")

# Heatmaps for cohort-level GSVA maps
ann135 <- data.frame(Group = pd135$group_bin, row.names = colnames(gsva135))
ann_colors <- list(Group = c(Control = "#4DAF4A", MASLD = "#377EB8"))

pheatmap(
  gsva135,
  annotation_col = ann135,
  annotation_colors = ann_colors,
  show_colnames = FALSE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = colorRampPalette(c("#053061", "white", "#67001F"))(100),
  main = "Cell-type scores: GSE135251 (MASLD)",
  filename = file.path(fig_dir, "Fig_CellDeconv_MASLD.pdf"),
  width = 9,
  height = 5
)
pheatmap(
  gsva135,
  annotation_col = ann135,
  annotation_colors = ann_colors,
  show_colnames = FALSE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = colorRampPalette(c("#053061", "white", "#67001F"))(100),
  main = "Cell-type scores: GSE135251 (MASLD)",
  filename = file.path(fig_dir, "Fig_CellDeconv_MASLD_Heatmap.pdf"),
  width = 9,
  height = 5
)
cat("Saved: Fig_CellDeconv_MASLD.pdf\n")

ann28 <- data.frame(Group = pd28[[gcol28]], row.names = colnames(gsva28))
pheatmap(
  gsva28,
  annotation_col = ann28,
  show_colnames = FALSE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = colorRampPalette(c("#053061", "white", "#67001F"))(100),
  main = "Cell-type scores: GSE28619 (AH-dominant ALD)",
  filename = file.path(fig_dir, "Fig_CellDeconv_ALD.pdf"),
  width = 7,
  height = 5
)
pheatmap(
  gsva28,
  annotation_col = ann28,
  show_colnames = FALSE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = colorRampPalette(c("#053061", "white", "#67001F"))(100),
  main = "Cell-type scores: GSE28619 (AH-dominant ALD)",
  filename = file.path(fig_dir, "Fig_CellDeconv_ALD_Heatmap.pdf"),
  width = 7,
  height = 5
)
cat("Saved: Fig_CellDeconv_ALD.pdf\n")

# Correlation map between cell scores and MASLD module eigengenes
wgcna_masld <- tryCatch(
  readRDS(file.path(out_dir, "WGCNA_MASLD.rds")),
  error = function(e) NULL
)

if (!is.null(wgcna_masld) && "MEs" %in% names(wgcna_masld)) {
  MEs <- wgcna_masld$MEs
  common_samples <- intersect(rownames(MEs), colnames(gsva135))
  cat("Common samples for module-cell correlation:", length(common_samples), "\n")

  if (length(common_samples) >= 10) {
    me_mat <- as.matrix(MEs[common_samples, , drop = FALSE])
    score_mat <- t(gsva135[, common_samples, drop = FALSE])

    cor_mat <- cor(score_mat, me_mat, use = "pairwise.complete.obs")
    if ("MEgrey" %in% colnames(cor_mat)) {
      cor_mat <- cor_mat[, colnames(cor_mat) != "MEgrey", drop = FALSE]
    }
    write.csv(as.data.frame(cor_mat), file.path(out_dir, "celltype_ME_correlation.csv"))
    cat("Correlation matrix written: celltype_ME_correlation.csv\n")

    module_strength <- apply(abs(cor_mat), 2, max, na.rm = TRUE)
    keep_modules <- names(sort(module_strength, decreasing = TRUE))[1:min(6, length(module_strength))]
    cor_main <- cor_mat[, keep_modules, drop = FALSE]

    cor_long <- as.data.frame(as.table(cor_main), stringsAsFactors = FALSE)
    names(cor_long) <- c("CellType", "Module", "Correlation")
    cor_long$Module <- factor(
      cor_long$Module,
      levels = names(sort(apply(abs(cor_main), 2, max, na.rm = TRUE), decreasing = TRUE))
    )
    cor_long$CellType <- factor(cor_long$CellType, levels = rev(rownames(cor_main)))

    p_heat <- ggplot(cor_long, aes(x = Module, y = CellType, fill = Correlation)) +
      geom_tile(color = "white", linewidth = 0.4) +
      geom_text(
        aes(label = ifelse(abs(Correlation) >= 0.4, sprintf("%.2f", Correlation), "")),
        size = 3
      ) +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#D6604D", limits = c(-1, 1)) +
      labs(
        title = "A  Module-cell type correlation map (top modules)",
        x = "MASLD module eigengenes",
        y = NULL,
        fill = "r"
      ) +
      theme_classic(base_size = 10.5) +
      theme(axis.text.x = element_text(angle = 30, hjust = 1))

    key_pairs <- cor_long %>%
      mutate(abs_r = abs(Correlation)) %>%
      arrange(desc(abs_r)) %>%
      slice_head(n = 8) %>%
      mutate(
        Pair = paste(CellType, Module, sep = " vs "),
        Pair = factor(Pair, levels = rev(Pair))
      )

    p_bar2 <- ggplot(key_pairs, aes(x = Pair, y = Correlation, fill = Correlation > 0)) +
      geom_col(width = 0.7, alpha = 0.9) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.4) +
      geom_text(
        aes(
          label = sprintf("r=%.2f", Correlation),
          hjust = ifelse(Correlation > 0, -0.08, 1.08)
        ),
        size = 2.9
      ) +
      scale_fill_manual(values = c("TRUE" = "#D6604D", "FALSE" = "#2166AC")) +
      coord_flip(clip = "off") +
      labs(
        title = "B  Strongest module-cell type associations",
        x = NULL,
        y = "Pearson correlation"
      ) +
      theme_classic(base_size = 10.5) +
      theme(
        legend.position = "none",
        plot.margin = margin(5.5, 35, 5.5, 5.5)
      )

    fig_corr <- p_heat / p_bar2 + patchwork::plot_layout(heights = c(1.1, 0.95))
    ggsave(file.path(fig_dir, "Fig_CellDeconv_ME_Corr.pdf"), fig_corr, width = 8.4, height = 8)
    ggsave(file.path(fig_dir, "Fig_CellDeconv_ME_Correlation.pdf"), fig_corr, width = 8.4, height = 8)
    cat("Saved: Fig_CellDeconv_ME_Corr.pdf\n")
  }
}

##############################################################
# Save results
##############################################################
saveRDS(
  list(
    gsva135 = gsva135,
    gsva28 = gsva28,
    gsva143 = gsva143,
    scores135 = scores135,
    scores28 = scores28,
    compare = compare_df
  ),
  file.path(out_dir, "cell_deconvolution_results.rds")
)

write.csv(scores135, file.path(tab_dir, "cell_scores_MASLD.csv"), row.names = FALSE)
write.csv(scores28, file.path(tab_dir, "cell_scores_ALD.csv"), row.names = FALSE)
write.csv(
  compare_df %>% pivot_wider(names_from = disease, values_from = delta_score),
  file.path(tab_dir, "cell_scores_MASLD_vs_ALD.csv"),
  row.names = FALSE
)

cat("\nScript 09 complete.\n")
