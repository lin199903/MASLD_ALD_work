##############################################################
# MASLD-ALD Study
# Script 15: GSE202379 single-cell anchoring + pseudobulk
#
# Target manuscript sections:
# - 3.6 Single-cell anchoring
# - 3.7 Pseudobulk analyses
##############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
})

ROOT_DIR <- "."
PROJ_DIR <- "MASLD_ALD"
DATA_DIR <- file.path(PROJ_DIR, "output", "data", "scst_core", "GSE202379")
SIG_DIR <- file.path(PROJ_DIR, "output", "data", "scst_signatures")
OUT_DATA_DIR <- file.path(PROJ_DIR, "output", "data", "scst_results")
OUT_FIG_DIR <- file.path(PROJ_DIR, "output", "figures")

dir.create(OUT_DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIG_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== Script 15: GSE202379 scRNA anchoring + pseudobulk ===\n")
cat("Data dir:", DATA_DIR, "\n")
cat("Signature dir:", SIG_DIR, "\n\n")

seurat_file <- file.path(DATA_DIR, "GSE202379_SeuratObject_AllCells.rds.gz")
if (!file.exists(seurat_file)) {
  stop("Missing GSE202379 Seurat object: ", seurat_file,
       "\nRun script 14 first.")
}

gunzip_once <- function(src_gz, dest_file) {
  if (file.exists(dest_file) && file.info(dest_file)$size > 0) return(invisible(dest_file))
  cat("Decompressing outer gzip layer:\n")
  cat("  src :", src_gz, "\n")
  cat("  dest:", dest_file, "\n")
  in_con <- gzfile(src_gz, open = "rb")
  out_con <- file(dest_file, open = "wb")
  on.exit({
    try(close(in_con), silent = TRUE)
    try(close(out_con), silent = TRUE)
  }, add = TRUE)
  repeat {
    buf <- readBin(in_con, what = "raw", n = 1024 * 1024)
    if (length(buf) == 0) break
    writeBin(buf, out_con)
  }
  invisible(dest_file)
}

read_gene_set <- function(file_name) {
  p <- file.path(SIG_DIR, file_name)
  if (!file.exists(p)) return(character(0))
  unique(readLines(p, warn = FALSE))
}

sig_list <- list(
  brown = read_gene_set("BROWN_MODULE_FULL.txt"),
  shared = read_gene_set("SHARED_DEG_COMPONENT.txt"),
  masld = read_gene_set("MASLD_ENRICHED_COMPONENT.txt"),
  ah_immune = read_gene_set("AH_DOMINANT_IMMUNE_COMPONENT.txt")
)
hub_interest <- read_gene_set("PRESPECIFIED_HUB_INTEREST.txt")

cat("Loading Seurat object...\n")
seurat_inner <- sub("\\.gz$", "", seurat_file)
gunzip_once(seurat_file, seurat_inner)
seu <- readRDS(seurat_inner)
cat("Cells:", ncol(seu), " Genes:", nrow(seu), "\n")
cat("Assays:", paste(Assays(seu), collapse = ", "), "\n")

if ("RNA" %in% Assays(seu)) {
  DefaultAssay(seu) <- "RNA"
}

assay_name <- DefaultAssay(seu)
mat_data <- GetAssayData(seu, assay = assay_name, layer = "data")

find_meta_col <- function(md, patterns, min_unique = 2, max_unique = 200) {
  nms <- names(md)
  lnms <- tolower(nms)
  for (pat in patterns) {
    idx <- grep(pat, lnms)
    if (length(idx) == 0) next
    for (i in idx) {
      u <- length(unique(md[[nms[i]]]))
      if (u >= min_unique && u <= max_unique) return(nms[i])
    }
  }
  NA_character_
}

md <- seu@meta.data

cell_col <- find_meta_col(
  md,
  patterns = c("celltype", "cell_type", "annotation", "annot", "cell.state", "cellstate", "cluster", "seurat_clusters")
)
donor_col <- find_meta_col(
  md,
  patterns = c("donor", "sample", "orig.ident", "patient", "individual", "subject", "library", "sampleid", "donor_id")
)
disease_col <- find_meta_col(
  md,
  patterns = c("disease", "diagnosis", "condition", "group", "status", "phenotype", "pathology", "disease_status", "dx")
)

if (is.na(cell_col)) cell_col <- "seurat_clusters"
if (is.na(donor_col)) donor_col <- "orig.ident"

if (is.na(disease_col)) {
  donor_vals <- as.character(md[[donor_col]])
  disease_guess <- ifelse(
    grepl("healthy|control|normal", donor_vals, ignore.case = TRUE), "Control",
    ifelse(grepl("nash|nafld|masld|mash|disease", donor_vals, ignore.case = TRUE), "Disease", "Unknown")
  )
  md$disease_group_inferred <- disease_guess
  disease_col <- "disease_group_inferred"
}

cat("Using metadata columns:\n")
cat("  cell state:", cell_col, "\n")
cat("  donor:", donor_col, "\n")
cat("  disease:", disease_col, "\n\n")

calc_signature_score <- function(mat, genes) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 3) {
    return(rep(NA_real_, ncol(mat)))
  }
  as.numeric(Matrix::colMeans(mat[g, , drop = FALSE]))
}

md$score_brown <- calc_signature_score(mat_data, sig_list$brown)
md$score_shared <- calc_signature_score(mat_data, sig_list$shared)
md$score_masld <- calc_signature_score(mat_data, sig_list$masld)
md$score_ah_immune <- calc_signature_score(mat_data, sig_list$ah_immune)

md$cell_state <- as.character(md[[cell_col]])
md$donor_id <- as.character(md[[donor_col]])
md$disease_group <- as.character(md[[disease_col]])
md$disease_binary <- ifelse(
  grepl("healthy|control|normal", md$disease_group, ignore.case = TRUE),
  "Control", "Disease"
)

cat("Unique disease_group labels:", length(unique(md$disease_group)), "\n")
cat("disease_binary counts:\n")
print(table(md$disease_binary))

# 3.6 cell-state anchoring summaries
cell_state_scores <- md %>%
  group_by(cell_state) %>%
  summarize(
    n_cells = n(),
    brown_mean = mean(score_brown, na.rm = TRUE),
    shared_mean = mean(score_shared, na.rm = TRUE),
    masld_mean = mean(score_masld, na.rm = TRUE),
    ah_immune_mean = mean(score_ah_immune, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(brown_mean))

hub_present <- intersect(hub_interest, rownames(mat_data))
if (length(hub_present) > 0) {
  hub_means <- sapply(hub_present, function(g) {
    tapply(as.numeric(mat_data[g, ]), md$cell_state, mean, na.rm = TRUE)
  })
  hub_df <- as.data.frame(hub_means)
  hub_df$cell_state <- rownames(hub_df)
  rownames(hub_df) <- NULL
} else {
  hub_df <- data.frame(cell_state = unique(md$cell_state))
}

write_csv(cell_state_scores, file.path(OUT_DATA_DIR, "GSE202379_cell_state_module_scores.csv"))
write_csv(hub_df, file.path(OUT_DATA_DIR, "GSE202379_hub_expression_by_cell_state.csv"))

# 3.7 donor x cell-state pseudobulk summaries
pseudobulk_scores <- md %>%
  group_by(donor_id, disease_group, disease_binary, cell_state) %>%
  summarize(
    n_cells = n(),
    brown_score = mean(score_brown, na.rm = TRUE),
    shared_score = mean(score_shared, na.rm = TRUE),
    masld_score = mean(score_masld, na.rm = TRUE),
    ah_immune_score = mean(score_ah_immune, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(pseudobulk_scores, file.path(OUT_DATA_DIR, "GSE202379_pseudobulk_module_scores.csv"))

# Compartment-focused statistics (if at least two disease groups)
major_compartments <- c("fibro", "hsc", "cholang", "macroph", "kupffer", "hepat")
pb_focus <- pseudobulk_scores %>%
  filter(grepl(paste(major_compartments, collapse = "|"), cell_state, ignore.case = TRUE))

pb_stats <- data.frame()
if (nrow(pb_focus) > 0 && length(unique(pb_focus$disease_binary)) >= 2) {
  metrics <- c("brown_score", "ah_immune_score")
  for (cs in unique(pb_focus$cell_state)) {
    dat_cs <- pb_focus[pb_focus$cell_state == cs, ]
    for (m in metrics) {
      ok <- is.finite(dat_cs[[m]])
      dat_m <- dat_cs[ok, ]
      if (nrow(dat_m) < 4 || length(unique(dat_m$disease_binary)) < 2) next
      p <- tryCatch(
        {
          stats::wilcox.test(dat_m[[m]] ~ dat_m$disease_binary)$p.value
        },
        error = function(e) NA_real_
      )
      pb_stats <- rbind(
        pb_stats,
        data.frame(cell_state = cs, metric = m, p_value = p, n = nrow(dat_m), stringsAsFactors = FALSE)
      )
    }
  }
}

if (nrow(pb_stats) > 0) {
  pb_stats$p_adj_bh <- p.adjust(pb_stats$p_value, method = "BH")
}
write_csv(pb_stats, file.path(OUT_DATA_DIR, "GSE202379_pseudobulk_stats.csv"))

# Figures (aggregated; publication-friendly placeholders)
plot_scores_long <- cell_state_scores %>%
  select(cell_state, brown_mean, shared_mean, masld_mean, ah_immune_mean) %>%
  pivot_longer(cols = -cell_state, names_to = "signature", values_to = "score")

fig6 <- ggplot(plot_scores_long, aes(x = signature, y = reorder(cell_state, score), fill = score)) +
  geom_tile() +
  scale_fill_viridis_c(option = "C") +
  labs(
    title = "GSE202379: Cell-state anchoring of bulk-derived signatures",
    x = "Signature",
    y = "Cell state",
    fill = "Mean score"
  ) +
  theme_minimal(base_size = 11)

ggsave(
  filename = file.path(OUT_FIG_DIR, "Fig6_scRNA_Anchoring_GSE202379.pdf"),
  plot = fig6, width = 8.5, height = 7
)

if (nrow(pb_focus) > 0) {
  pb_long <- pb_focus %>%
    select(donor_id, disease_binary, cell_state, brown_score, ah_immune_score) %>%
    pivot_longer(cols = c(brown_score, ah_immune_score), names_to = "signature", values_to = "score")

  fig7 <- ggplot(pb_long, aes(x = disease_binary, y = score, color = disease_binary)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.2) +
    geom_jitter(width = 0.15, alpha = 0.6, size = 1.5) +
    facet_grid(signature ~ cell_state, scales = "free_y") +
    labs(
      title = "GSE202379 pseudobulk module scores (donor x cell state)",
      x = "Disease group",
      y = "Pseudobulk score"
    ) +
    theme_bw(base_size = 10) +
    theme(legend.position = "none")

  ggsave(
    filename = file.path(OUT_FIG_DIR, "Fig7_Pseudobulk_GSE202379.pdf"),
    plot = fig7, width = 13, height = 7
  )
}

session_info_path <- file.path(OUT_DATA_DIR, "GSE202379_sc_anchor_sessionInfo.txt")
writeLines(capture.output(sessionInfo()), session_info_path)

cat("\nSaved outputs:\n")
cat(" -", file.path(OUT_DATA_DIR, "GSE202379_cell_state_module_scores.csv"), "\n")
cat(" -", file.path(OUT_DATA_DIR, "GSE202379_hub_expression_by_cell_state.csv"), "\n")
cat(" -", file.path(OUT_DATA_DIR, "GSE202379_pseudobulk_module_scores.csv"), "\n")
cat(" -", file.path(OUT_DATA_DIR, "GSE202379_pseudobulk_stats.csv"), "\n")
cat(" -", file.path(OUT_FIG_DIR, "Fig6_scRNA_Anchoring_GSE202379.pdf"), "\n")
cat(" -", file.path(OUT_FIG_DIR, "Fig7_Pseudobulk_GSE202379.pdf"), "\n")
cat("\n=== Script 15 complete ===\n")
