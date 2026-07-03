##############################################################
# MASLD-ALD Study
# Script 17: GSE278662 spatial contextualization
#
# Target manuscript section:
# - 3.9 Spatial contextualization
##############################################################

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
})

ROOT_DIR <- "."
PROJ_DIR <- "MASLD_ALD"
SP_DIR <- file.path(PROJ_DIR, "output", "data", "scst_core", "GSE278662")
SIG_DIR <- file.path(PROJ_DIR, "output", "data", "scst_signatures")
OUT_DATA_DIR <- file.path(PROJ_DIR, "output", "data", "scst_results")
OUT_FIG_DIR <- file.path(PROJ_DIR, "output", "figures")
OUT_TABLE_DIR <- file.path(PROJ_DIR, "output", "tables")

dir.create(OUT_DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== Script 17: GSE278662 spatial contextualization ===\n")

read_gene_set <- function(file_name) {
  p <- file.path(SIG_DIR, file_name)
  if (!file.exists(p)) return(character(0))
  unique(readLines(p, warn = FALSE))
}

sig_brown <- read_gene_set("BROWN_MODULE_FULL.txt")
sig_ah <- read_gene_set("AH_DOMINANT_IMMUNE_COMPONENT.txt")

if (length(sig_brown) == 0 || length(sig_ah) == 0) {
  stop("Missing signature files in ", SIG_DIR)
}

mm_files <- list.files(SP_DIR, pattern = "_matrix\\.mtx\\.gz$", full.names = TRUE)
if (length(mm_files) == 0) stop("No matrix.mtx.gz files found in ", SP_DIR)

sample_ids <- sub("^GSE278662_(.+)_matrix\\.mtx\\.gz$", "\\1", basename(mm_files))

score_all <- list()
i <- 1L

for (sid in sample_ids) {
  cat("Processing sample:", sid, "\n")
  f_mtx <- file.path(SP_DIR, paste0("GSE278662_", sid, "_matrix.mtx.gz"))
  f_barc <- file.path(SP_DIR, paste0("GSE278662_", sid, "_barcodes.tsv.gz"))
  f_feat <- file.path(SP_DIR, paste0("GSE278662_", sid, "_features.tsv.gz"))
  f_pos <- file.path(SP_DIR, paste0("GSE278662_", sid, "_tissue_positions.csv.gz"))
  if (!all(file.exists(c(f_mtx, f_barc, f_feat, f_pos)))) next

  m <- Matrix::readMM(gzfile(f_mtx))
  m <- as(m, "dgCMatrix")
  barcodes <- read.delim(gzfile(f_barc), header = FALSE, stringsAsFactors = FALSE)$V1
  feats <- read.delim(gzfile(f_feat), header = FALSE, stringsAsFactors = FALSE)
  colnames(m) <- barcodes
  rownames(m) <- feats$V2

  # Keep gene-expression features where label exists
  if (ncol(feats) >= 3) {
    keep <- feats$V3 == "Gene Expression"
    m <- m[keep, , drop = FALSE]
  }

  lib_size <- Matrix::colSums(m)
  lib_size[lib_size == 0] <- 1

  calc_score <- function(sig) {
    g <- intersect(sig, rownames(m))
    if (length(g) < 5) return(list(score = rep(NA_real_, ncol(m)), n_genes = length(g)))
    raw_mean <- Matrix::colSums(m[g, , drop = FALSE]) / length(g)
    score <- log1p((raw_mean / lib_size) * 1e4)
    list(score = as.numeric(score), n_genes = length(g))
  }

  s_brown <- calc_score(sig_brown)
  s_ah <- calc_score(sig_ah)

  pos <- read.csv(gzfile(f_pos), stringsAsFactors = FALSE)
  names(pos) <- tolower(names(pos))
  # Expected columns: barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres
  if (!all(c("barcode", "in_tissue", "array_row", "array_col") %in% names(pos))) next

  df <- data.frame(
    barcode = colnames(m),
    brown_score = s_brown$score,
    ah_immune_score = s_ah$score,
    sample_id = sid,
    stringsAsFactors = FALSE
  ) %>%
    left_join(pos, by = "barcode") %>%
    mutate(
      disease_group = ifelse(grepl("^sah", sample_id, ignore.case = TRUE), "AH", "Control"),
      n_brown_genes = s_brown$n_genes,
      n_ah_genes = s_ah$n_genes
    )

  score_all[[i]] <- df
  i <- i + 1L
}

score_df <- bind_rows(score_all)
if (nrow(score_df) == 0) stop("No spatial score data generated.")

score_tissue <- score_df %>% filter(in_tissue == 1)

write_csv(score_df, file.path(OUT_DATA_DIR, "GSE278662_spatial_signature_scores_allspots.csv"))
write_csv(score_tissue, file.path(OUT_DATA_DIR, "GSE278662_spatial_signature_scores_intissue.csv"))

sum_by_sample <- score_tissue %>%
  group_by(sample_id, disease_group) %>%
  summarize(
    n_spots = n(),
    brown_median = median(brown_score, na.rm = TRUE),
    brown_mean = mean(brown_score, na.rm = TRUE),
    ah_median = median(ah_immune_score, na.rm = TRUE),
    ah_mean = mean(ah_immune_score, na.rm = TRUE),
    n_brown_genes = max(n_brown_genes, na.rm = TRUE),
    n_ah_genes = max(n_ah_genes, na.rm = TRUE),
    .groups = "drop"
  )

p_brown <- tryCatch(
  wilcox.test(score_tissue$brown_score ~ score_tissue$disease_group, exact = FALSE)$p.value,
  error = function(e) NA_real_
)
p_ah <- tryCatch(
  wilcox.test(score_tissue$ah_immune_score ~ score_tissue$disease_group, exact = FALSE)$p.value,
  error = function(e) NA_real_
)

fmt_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  format.pval(p, digits = 3, eps = 2.2e-16)
}

stats_group <- tibble::tibble(
  metric = c("brown_score", "ah_immune_score"),
  p_wilcox_AH_vs_Control = c(p_brown, p_ah),
  p_wilcox_label = c(fmt_p(p_brown), fmt_p(p_ah))
)

write_csv(sum_by_sample, file.path(OUT_DATA_DIR, "GSE278662_spatial_summary_by_sample.csv"))
write_csv(stats_group, file.path(OUT_DATA_DIR, "GSE278662_spatial_group_stats.csv"))

plot_box <- score_tissue %>%
  select(sample_id, disease_group, brown_score, ah_immune_score) %>%
  pivot_longer(cols = c(brown_score, ah_immune_score), names_to = "signature", values_to = "score")

fig_box <- ggplot(plot_box, aes(x = disease_group, y = score, fill = disease_group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.4) +
  geom_jitter(width = 0.18, alpha = 0.25, size = 0.6) +
  facet_wrap(~signature, scales = "free_y") +
  labs(
    title = "GSE278662 spatial contextualization: signature scores",
    subtitle = "In-tissue spots only",
    x = "Group",
    y = "Spatial signature score"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")

ggsave(file.path(OUT_FIG_DIR, "Fig8B_Spatial_Signature_Boxplot_GSE278662.pdf"), fig_box, width = 8, height = 5)

plot_map <- score_tissue %>%
  select(sample_id, disease_group, array_col, array_row, brown_score, ah_immune_score) %>%
  pivot_longer(cols = c(brown_score, ah_immune_score), names_to = "signature", values_to = "score")

fig_map <- ggplot(plot_map, aes(x = array_col, y = -array_row, color = score)) +
  geom_point(size = 0.45) +
  scale_color_viridis_c(option = "C") +
  facet_grid(signature ~ sample_id) +
  labs(
    title = "GSE278662 spatial maps of fibrosis and AH-immune signatures",
    x = "Array column",
    y = "Array row",
    color = "Score"
  ) +
  theme_minimal(base_size = 8)

ggsave(file.path(OUT_FIG_DIR, "Fig8C_Spatial_Maps_GSE278662.pdf"), fig_map, width = 12, height = 6)

# Audit note
audit_lines <- c(
  "Spatial contextualization audit:",
  "- Dataset: GSE278662 (Visium) processed at spot level.",
  "- Signature scoring performed with within-sample library-size normalization.",
  "- Region-level pathology labels (portal/periportal/fibrotic) are not explicitly provided in downloaded files.",
  "- Current spatial layer is interpreted as contextual localization, not matched cross-platform validation."
)
writeLines(audit_lines, file.path(OUT_TABLE_DIR, "spatial_contextualization_audit.txt"))

cat("Saved spatial outputs and audit.\n")
cat("=== Script 17 complete ===\n")
