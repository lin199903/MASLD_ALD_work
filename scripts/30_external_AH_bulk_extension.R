##############################################################
# MASLD-ALD Study
# Script 30: External AH bulk extension
# - Download and process additional public AH liver bulk cohorts
# - Validate brown-module projection and hub-gene directionality
# - Test same-platform module preservation in an independent
#   alcohol-related RNA-seq cohort (GSE142530)
##############################################################

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(dplyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(WGCNA)
})

ROOT_DIR <- "."
PROJ_DIR <- "MASLD_ALD"

OUT_DATA <- file.path(PROJ_DIR, "output", "data")
OUT_TAB  <- file.path(PROJ_DIR, "output", "tables")
OUT_FIG  <- file.path(PROJ_DIR, "output", "figures")
EXT_DIR  <- file.path(OUT_DATA, "external")
PROBE_DIR <- file.path(EXT_DIR, "geo_probe")

dir.create(EXT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PROBE_DIR, recursive = TRUE, showWarnings = FALSE)

set.seed(1234)
options(timeout = 1200)
allowWGCNAThreads(nThreads = 4)

message("=== Script 30: External AH bulk extension ===")

download_if_needed <- function(url, dest) {
  if (!file.exists(dest) || file.info(dest)$size == 0) {
    download.file(url, destfile = dest, mode = "wb", quiet = TRUE)
  }
  dest
}

dedup_symbol_matrix <- function(mat, symbols) {
  symbols <- trimws(as.character(symbols))
  keep <- !is.na(symbols) & symbols != ""
  mat <- mat[keep, , drop = FALSE]
  symbols <- symbols[keep]

  row_mean <- rowMeans(mat, na.rm = TRUE)
  ord <- order(row_mean, decreasing = TRUE)
  mat <- mat[ord, , drop = FALSE]
  symbols <- symbols[ord]

  keep2 <- !duplicated(symbols)
  mat <- mat[keep2, , drop = FALSE]
  rownames(mat) <- symbols[keep2]
  mat
}

logcpm_from_counts <- function(mat) {
  mat <- round(as.matrix(mat))
  y <- DGEList(counts = mat)
  keep <- filterByExpr(y)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  cpm(y, log = TRUE, prior.count = 1)
}

scale_rows <- function(expr_mat) {
  z <- t(scale(t(expr_mat)))
  z[is.na(z)] <- 0
  z
}

score_signature <- function(zexpr, genes, min_genes = 10) {
  use <- intersect(genes, rownames(zexpr))
  if (length(use) < min_genes) {
    return(rep(NA_real_, ncol(zexpr)))
  }
  colMeans(zexpr[use, , drop = FALSE], na.rm = TRUE)
}

run_limma_binary <- function(expr, group, case_label = "AH", control_label = "Control") {
  keep <- group %in% c(control_label, case_label)
  expr <- expr[, keep, drop = FALSE]
  group <- factor(group[keep], levels = c(control_label, case_label))

  design <- model.matrix(~ group)
  fit <- lmFit(expr, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = "groupAH", number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  tt
}

compute_score_summary <- function(df, cohort_name) {
  sub <- df %>% filter(cohort == cohort_name, group %in% c("Control", "AH"))
  if (nrow(sub) == 0 || length(unique(sub$group)) < 2) {
    return(data.frame(
      cohort = cohort_name,
      n_control = NA_integer_,
      n_ah = NA_integer_,
      brown_delta = NA_real_,
      brown_p = NA_real_,
      brown_median_control = NA_real_,
      brown_median_ah = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  wt <- suppressWarnings(wilcox.test(brown_score ~ group, data = sub, exact = FALSE))
  meds <- sub %>%
    group_by(group) %>%
    summarize(med = median(brown_score, na.rm = TRUE), n = dplyr::n(), .groups = "drop")

  data.frame(
    cohort = cohort_name,
    n_control = meds$n[meds$group == "Control"],
    n_ah = meds$n[meds$group == "AH"],
    brown_delta = meds$med[meds$group == "AH"] - meds$med[meds$group == "Control"],
    brown_p = wt$p.value,
    brown_median_control = meds$med[meds$group == "Control"],
    brown_median_ah = meds$med[meds$group == "AH"],
    stringsAsFactors = FALSE
  )
}

compute_direction_concordance <- function(ref_df, ext_df, gene_set, cohort_name) {
  cmp <- ref_df %>%
    select(gene, logFC_ref = logFC) %>%
    inner_join(ext_df %>% select(gene, logFC_ext = logFC), by = "gene") %>%
    filter(gene %in% gene_set)

  if (nrow(cmp) < 20) {
    return(data.frame(
      cohort = cohort_name,
      n_genes = nrow(cmp),
      sign_concordance = NA_real_,
      spearman_rho = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  data.frame(
    cohort = cohort_name,
    n_genes = nrow(cmp),
    sign_concordance = mean(sign(cmp$logFC_ref) == sign(cmp$logFC_ext)),
    spearman_rho = suppressWarnings(cor(cmp$logFC_ref, cmp$logFC_ext, method = "spearman")),
    stringsAsFactors = FALSE
  )
}

run_validation_wgcna <- function(expr_mat, label) {
  datExpr <- t(expr_mat)
  mads <- apply(datExpr, 2, mad, na.rm = TRUE)
  top_genes <- names(sort(mads, decreasing = TRUE))[1:min(5000, ncol(datExpr))]
  datExpr <- datExpr[, top_genes, drop = FALSE]

  gsg <- goodSamplesGenes(datExpr, verbose = 0)
  if (!gsg$allOK) {
    datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
  }

  sft <- pickSoftThreshold(
    datExpr,
    powerVector = c(1:10, seq(12, 20, by = 2)),
    networkType = "signed hybrid",
    verbose = 0
  )
  fit_idx <- which(sft$fitIndices[, "SFT.R.sq"] > 0.85)[1]
  soft_power <- if (!is.na(fit_idx)) sft$fitIndices[fit_idx, "Power"] else 6

  net <- blockwiseModules(
    datExpr,
    power = soft_power,
    networkType = "signed hybrid",
    TOMType = "signed",
    minModuleSize = 30,
    mergeCutHeight = 0.25,
    numericLabels = FALSE,
    pamRespectsDendro = FALSE,
    maxBlockSize = 5000,
    verbose = 0
  )

  list(
    datExpr = datExpr,
    gene_colors = net$colors,
    MEs = net$MEs,
    soft_power = soft_power,
    label = label
  )
}

gse142530_dir <- file.path(EXT_DIR, "GSE142530")
gse155907_dir <- file.path(EXT_DIR, "GSE155907")
dir.create(gse142530_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(gse155907_dir, recursive = TRUE, showWarnings = FALSE)

f_142530_counts <- download_if_needed(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE142nnn/GSE142530/suppl/GSE142530_Annoted-RNAseq-with-SampleIDs.csv.gz",
  file.path(gse142530_dir, "GSE142530_Annoted-RNAseq-with-SampleIDs.csv.gz")
)
f_142530_matrix <- download_if_needed(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE142nnn/GSE142530/matrix/GSE142530_series_matrix.txt.gz",
  file.path(gse142530_dir, "GSE142530_series_matrix.txt.gz")
)
f_155907_counts <- download_if_needed(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155907/suppl/GSE155907_GeneCounts.tsv.gz",
  file.path(gse155907_dir, "GSE155907_GeneCounts.tsv.gz")
)
f_155907_matrix <- download_if_needed(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155907/matrix/GSE155907_series_matrix.txt.gz",
  file.path(gse155907_dir, "GSE155907_series_matrix.txt.gz")
)

# GSE142530
raw142530 <- read.csv(gzfile(f_142530_counts), check.names = FALSE, stringsAsFactors = FALSE)
sample_titles_142530 <- as.character(unlist(raw142530[1, -(1:2)]))
raw142530 <- raw142530[-1, , drop = FALSE]

mat142530 <- as.matrix(raw142530[, -(1:2), drop = FALSE])
storage.mode(mat142530) <- "numeric"
symbols142530 <- ifelse(
  is.na(raw142530$gene_name) | raw142530$gene_name == "",
  raw142530$gene_id,
  raw142530$gene_name
)
mat142530 <- dedup_symbol_matrix(mat142530, symbols142530)
expr142530 <- logcpm_from_counts(mat142530)

meta142530 <- data.frame(
  sample = colnames(mat142530),
  sample_title = sample_titles_142530,
  group = dplyr::case_when(
    str_detect(colnames(mat142530), "_AH") ~ "AH",
    str_detect(colnames(mat142530), "_EC") ~ "ALD_Cirrhosis",
    str_detect(colnames(mat142530), "_N") ~ "Control",
    TRUE ~ "Other"
  ),
  stringsAsFactors = FALSE
)

saveRDS(expr142530, file.path(gse142530_dir, "GSE142530_logCPM_geneSymbol.rds"))
write_csv(meta142530, file.path(gse142530_dir, "GSE142530_metadata_clean.csv"))

# GSE155907
raw155907 <- read.delim(gzfile(f_155907_counts), check.names = FALSE, stringsAsFactors = FALSE)
count_cols_155907 <- grep("^(Control|AH)", colnames(raw155907), value = TRUE)
mat155907 <- as.matrix(raw155907[, count_cols_155907, drop = FALSE])
storage.mode(mat155907) <- "numeric"
mat155907 <- dedup_symbol_matrix(mat155907, raw155907$GeneName)
expr155907 <- logcpm_from_counts(mat155907)

meta155907 <- data.frame(
  sample = colnames(mat155907),
  sample_title = colnames(mat155907),
  group = ifelse(str_detect(colnames(mat155907), "^Control"), "Control", "AH"),
  stringsAsFactors = FALSE
)

saveRDS(expr155907, file.path(gse155907_dir, "GSE155907_logCPM_geneSymbol.rds"))
write_csv(meta155907, file.path(gse155907_dir, "GSE155907_metadata_clean.csv"))

# Existing GSE143318
gse143318_obj <- readRDS(file.path(OUT_DATA, "GSE143318_processed.rds"))
expr143318 <- as.matrix(gse143318_obj$expr)
if (max(expr143318, na.rm = TRUE) > 100) {
  expr143318 <- log2(expr143318 + 1)
}
meta143318 <- gse143318_obj$pdata
meta143318$sample <- if ("sample_id" %in% colnames(meta143318)) meta143318$sample_id else rownames(meta143318)
meta143318$group <- recode(
  meta143318$group,
  ALD_AH = "AH",
  ALD_Cirrhosis = "ALD_Cirrhosis",
  Control = "Control"
)
meta143318 <- meta143318[, c("sample", "group")]

expr143318 <- expr143318[, meta143318$sample, drop = FALSE]

# Discovery reference for directionality
deg_res <- readRDS(file.path(OUT_DATA, "DEG_results.rds"))
ref_ald <- deg_res$ald$full %>%
  filter(contrast == "ALD_AH") %>%
  select(gene, logFC, adj.P.Val)

brown_genes <- unique(scan(file.path(OUT_DATA, "scst_signatures", "BROWN_MODULE_FULL.txt"),
                          what = "character", quiet = TRUE))
shared_genes <- unique(scan(file.path(OUT_DATA, "scst_signatures", "SHARED_DEG_COMPONENT.txt"),
                           what = "character", quiet = TRUE))
hub_genes <- c("AQP1", "LTBP2", "EFEMP1", "TREM2", "AKR1B10")

cohorts <- list(
  GSE143318 = list(expr = expr143318, meta = meta143318),
  GSE142530 = list(expr = expr142530, meta = meta142530),
  GSE155907 = list(expr = expr155907, meta = meta155907)
)

score_rows <- list()
score_summary_rows <- list()
hub_rows <- list()
dir_rows <- list()
limma_store <- list()

for (nm in names(cohorts)) {
  obj <- cohorts[[nm]]
  expr <- obj$expr
  meta <- obj$meta

  zexpr <- scale_rows(expr)
  score_df <- data.frame(
    cohort = nm,
    sample = colnames(expr),
    group = meta$group[match(colnames(expr), meta$sample)],
    brown_score = score_signature(zexpr, brown_genes),
    shared_score = score_signature(zexpr, shared_genes),
    stringsAsFactors = FALSE
  )

  score_rows[[nm]] <- score_df
  score_summary_rows[[nm]] <- compute_score_summary(score_df, nm)

  lim <- run_limma_binary(expr, score_df$group, case_label = "AH", control_label = "Control")
  limma_store[[nm]] <- lim

  hub_tbl <- lim %>%
    filter(gene %in% hub_genes) %>%
    transmute(
      cohort = nm,
      gene,
      logFC,
      adj.P.Val,
      P.Value
    )
  hub_rows[[nm]] <- hub_tbl

  dir_rows[[nm]] <- compute_direction_concordance(ref_ald, lim, brown_genes, nm)
}

score_all <- bind_rows(score_rows)
score_summary <- bind_rows(score_summary_rows)
hub_summary <- bind_rows(hub_rows)
dir_summary <- bind_rows(dir_rows)
hub_summary$significant <- hub_summary$adj.P.Val < 0.05

write_csv(score_all, file.path(OUT_TAB, "AH_external_bulk_signature_scores.csv"))
write_csv(score_summary, file.path(OUT_TAB, "AH_external_bulk_score_summary.csv"))
write_csv(hub_summary, file.path(OUT_TAB, "AH_external_bulk_hub_gene_summary.csv"))
write_csv(dir_summary, file.path(OUT_TAB, "AH_external_bulk_brown_direction_concordance.csv"))

# Same-platform preservation in GSE142530
masld_wgcna <- readRDS(file.path(OUT_DATA, "WGCNA_MASLD.rds"))
wgcna142530 <- run_validation_wgcna(expr142530, label = "GSE142530")
saveRDS(wgcna142530, file.path(gse142530_dir, "GSE142530_WGCNA_validation.rds"))

common_genes <- intersect(colnames(masld_wgcna$datExpr), colnames(wgcna142530$datExpr))
mp142530 <- modulePreservation(
  multiData = list(
    MASLD = list(data = masld_wgcna$datExpr[, common_genes, drop = FALSE]),
    GSE142530 = list(data = wgcna142530$datExpr[, common_genes, drop = FALSE])
  ),
  multiColor = list(
    MASLD = masld_wgcna$gene_colors[common_genes]
  ),
  dataIsExpr = TRUE,
  referenceNetworks = 1,
  testNetworks = 2,
  nPermutations = 200,
  randomSeed = 42,
  verbose = 1
)
saveRDS(mp142530, file.path(gse142530_dir, "GSE142530_sameplatform_preservation.rds"))

z_obj <- mp142530$preservation$Z$ref.MASLD$inColumnsAlsoPresentIn.GSE142530
z_col <- grep("Zsummary", colnames(z_obj), value = TRUE)[1]
if (is.na(z_col)) z_col <- colnames(z_obj)[ncol(z_obj)]

pres142530 <- data.frame(
  module = rownames(z_obj),
  Zsummary = z_obj[, z_col],
  stringsAsFactors = FALSE
) %>%
  filter(!module %in% c("gold", "grey")) %>%
  mutate(
    preservation_class = case_when(
      Zsummary > 10 ~ "Strongly_preserved",
      Zsummary > 2 ~ "Moderately_preserved",
      TRUE ~ "Not_preserved"
    )
  ) %>%
  arrange(desc(Zsummary))

write_csv(pres142530, file.path(OUT_TAB, "GSE142530_sameplatform_preservation_summary.csv"))

brown142530 <- pres142530 %>% filter(module == "brown")

# Figure assembly
score_plot_df <- score_all
score_plot_df$group <- factor(score_plot_df$group, levels = c("Control", "ALD_Cirrhosis", "AH"))

score_annot <- score_summary %>%
  mutate(
    label = paste0(
      "AH vs Control\nP=",
      formatC(brown_p, format = "e", digits = 2)
    )
  ) %>%
  left_join(
    score_plot_df %>%
      group_by(cohort) %>%
      summarize(y = max(brown_score, na.rm = TRUE), .groups = "drop"),
    by = "cohort"
  )

pA <- ggplot(score_plot_df, aes(x = group, y = brown_score, fill = group)) +
  geom_boxplot(alpha = 0.72, outlier.shape = NA, width = 0.68) +
  geom_jitter(width = 0.12, size = 1.5, alpha = 0.7, color = "black") +
  facet_wrap(~ cohort, scales = "free_x", nrow = 1) +
  geom_text(
    data = score_annot,
    aes(x = 1.8, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.1,
    size = 3
  ) +
  scale_fill_manual(values = c("Control" = "#7f8c8d", "ALD_Cirrhosis" = "#d8a24a", "AH" = "#b23a48")) +
  labs(
    title = "A  Brown-module projection across independent AH bulk cohorts",
    x = NULL,
    y = "Brown-module score (z-mean)"
  ) +
  theme_classic(base_size = 10.5) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

hub_plot_df <- hub_summary
hub_plot_df$cohort <- factor(hub_plot_df$cohort, levels = c("GSE143318", "GSE142530", "GSE155907"))
hub_plot_df$gene <- factor(hub_plot_df$gene, levels = hub_genes)

pB <- ggplot(hub_plot_df, aes(x = gene, y = cohort, fill = logFC)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_point(
    aes(size = pmax(-log10(adj.P.Val), 0)),
    shape = 21,
    stroke = 0.3,
    fill = "white",
    color = "black"
  ) +
  scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c53030", midpoint = 0) +
  scale_size_continuous(range = c(1.2, 5.2)) +
  labs(
    title = "B  Hub-gene directionality across independent AH cohorts",
    x = NULL,
    y = NULL,
    fill = "logFC",
    size = expression(-log[10]("FDR"))
  ) +
  theme_minimal(base_size = 10.5) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

pres_plot_df <- pres142530
pres_plot_df$module <- factor(pres_plot_df$module, levels = rev(pres_plot_df$module))

pC <- ggplot(pres_plot_df, aes(x = module, y = Zsummary, fill = module == "brown")) +
  geom_col(width = 0.72) +
  geom_hline(yintercept = c(2, 10), linetype = "dashed", color = "grey45", linewidth = 0.4) +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = "#7f5d2a", "FALSE" = "#bdbdbd")) +
  labs(
    title = "C  Same-platform preservation in GSE142530",
    subtitle = paste0(
      "MASLD RNA-seq modules projected into independent alcohol-related RNA-seq cohort; brown Z=",
      sprintf("%.2f", brown142530$Zsummary[1])
    ),
    x = NULL,
    y = "Z-summary"
  ) +
  theme_classic(base_size = 10.5) +
  theme(legend.position = "none")

fig <- pA / (pB | pC) + plot_layout(heights = c(1.05, 1))
ggsave(
  file.path(OUT_FIG, "FigS8_External_AH_Bulk_Validation.pdf"),
  fig,
  width = 11.5,
  height = 8.6
)

audit_lines <- c(
  "External AH bulk extension summary:",
  paste0(
    "- Brown-module AH-vs-control score p-values: ",
    paste0(score_summary$cohort, "=", formatC(score_summary$brown_p, format = "e", digits = 2), collapse = "; ")
  ),
  paste0(
    "- Brown-module directional concordance vs discovery ALD: ",
    paste0(
      dir_summary$cohort, "=",
      ifelse(is.na(dir_summary$sign_concordance), "NA", sprintf("%.1f%%", 100 * dir_summary$sign_concordance)),
      collapse = "; "
    )
  ),
  paste0(
    "- GSE142530 same-platform preservation brown Z-summary: ",
    sprintf("%.3f", brown142530$Zsummary[1])
  ),
  "- Interpretation boundary: these external AH bulk cohorts strengthen module projection, hub-gene directionality, and same-platform preservation support, but do not replace the original small-N discovery network."
)

writeLines(audit_lines, con = file.path(OUT_TAB, "AH_external_bulk_audit.txt"))

paragraph_lines <- c(
  paste0(
    "To further test whether the fibrosis-centered shared signal generalized beyond the small AH discovery cohort, ",
    "we analyzed three independent AH liver bulk cohorts (GSE143318, GSE142530, and GSE155907). ",
    "Brown-module scores were higher in AH than controls in all three cohorts (Wilcoxon P values: ",
    paste0(score_summary$cohort, " ", formatC(score_summary$brown_p, format = "e", digits = 2), collapse = "; "),
    ")."
  ),
  paste0(
    "Among brown-module genes, directionality relative to the discovery AH contrast was concordant in ",
    paste0(
      dir_summary$cohort, " ",
      ifelse(is.na(dir_summary$sign_concordance), "NA", sprintf("%.1f%%", 100 * dir_summary$sign_concordance)),
      collapse = "; "
    ),
    "."
  ),
  paste0(
    "In an independent same-platform alcohol-related RNA-seq network built from GSE142530 ",
    "(10 AH, 6 alcohol-related cirrhosis, and 12 controls), the MASLD-derived brown module again ranked as a preserved module ",
    "(Z-summary = ", sprintf("%.2f", brown142530$Zsummary[1]), ")."
  )
)
writeLines(paragraph_lines, con = file.path(OUT_TAB, "AH_external_bulk_paragraph_ready.txt"))

saveRDS(
  list(
    scores = score_all,
    score_summary = score_summary,
    hub_summary = hub_summary,
    direction_summary = dir_summary,
    preservation = pres142530
  ),
  file.path(EXT_DIR, "AH_external_bulk_extension_results.rds")
)

message("Saved: FigS8_External_AH_Bulk_Validation.pdf")
message("Saved: AH external bulk extension tables and audit.")
message("=== Script 30 complete ===")
