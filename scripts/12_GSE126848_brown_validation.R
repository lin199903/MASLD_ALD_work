##############################################################
# MASLD-ALD Study
# Script 12: External validation of MASLD brown module in GSE126848
# Note: GEO metadata for GSE126848 includes disease categories
# (healthy/obese/NAFLD/NASH) but not fibrosis-stage annotations.
##############################################################


suppressMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"
tab_dir <- "MASLD_ALD/output/tables"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

counts_file <- file.path(out_dir, "GSE126848_Gene_counts_raw.txt.gz")
counts_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126848/suppl/",
  "GSE126848_Gene_counts_raw.txt.gz"
)

series_local_root <- "GSE126848_series_matrix.txt.gz"
series_local_out <- file.path(out_dir, "GSE126848_series_matrix.txt.gz")
series_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126848/matrix/",
  "GSE126848_series_matrix.txt.gz"
)

download_if_missing <- function(url, dest) {
  if (!file.exists(dest)) {
    cat("Downloading:", basename(dest), "\n")
    options(timeout = 600)
    download.file(url, dest, mode = "wb")
  }
}

download_if_missing(counts_url, counts_file)

if (file.exists(series_local_out)) {
  series_file <- series_local_out
} else if (file.exists(series_local_root)) {
  series_file <- series_local_root
} else {
  download_if_missing(series_url, series_local_out)
  series_file <- series_local_out
}

parse_series_line <- function(lines, prefix) {
  hit <- grep(paste0("^", prefix, "\t"), lines, value = TRUE)
  if (length(hit) == 0) stop("Missing line in series matrix: ", prefix)
  vals <- strsplit(hit[1], "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", vals)
}

cat("Parsing series matrix metadata...\n")
series_lines <- readLines(gzfile(series_file), warn = FALSE)
sample_geo <- parse_series_line(series_lines, "!Sample_geo_accession")
sample_title <- parse_series_line(series_lines, "!Sample_title")

char_lines <- grep("^!Sample_characteristics_ch1\t", series_lines, value = TRUE)
disease_line <- char_lines[grepl("disease:", char_lines, ignore.case = TRUE)][1]
if (is.na(disease_line)) {
  stop("Could not locate disease line in !Sample_characteristics_ch1")
}
disease_vals <- strsplit(disease_line, "\t", fixed = TRUE)[[1]][-1]
disease_vals <- gsub('^"|"$', "", disease_vals)
disease_vals <- trimws(sub(".*disease:\\s*", "", disease_vals, ignore.case = TRUE))

meta <- data.frame(
  sample_geo = sample_geo,
  sample_title = sample_title,
  disease = disease_vals,
  stringsAsFactors = FALSE
)

cat("Metadata groups:\n")
print(table(meta$disease))

cat("Loading raw counts...\n")
dt <- fread(counts_file)
if (nrow(dt) < 2) stop("Counts table has insufficient rows")

# First row stores sample keys; expression starts from second row.
sample_key <- as.character(unlist(dt[1, -1, with = FALSE]))
count_dt <- dt[-1]
gene_id <- count_dt[[1]]
count_mat <- as.matrix(count_dt[, -1, with = FALSE])
storage.mode(count_mat) <- "numeric"
rownames(count_mat) <- gene_id

if (ncol(count_mat) != nrow(meta)) {
  stop(
    "Sample count mismatch: count columns=", ncol(count_mat),
    " metadata rows=", nrow(meta)
  )
}
colnames(count_mat) <- meta$sample_geo
cat("Count matrix dim:", dim(count_mat)[1], "x", dim(count_mat)[2], "\n")

cat("Mapping ENSEMBL IDs to symbols...\n")
ens_ids <- sub("\\..*$", "", rownames(count_mat))
map_df <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(ens_ids),
  columns = "SYMBOL",
  keytype = "ENSEMBL"
)
sym <- map_df$SYMBOL[match(ens_ids, map_df$ENSEMBL)]

annot <- data.frame(
  idx = seq_along(sym),
  symbol = sym,
  mean_count = rowMeans(count_mat, na.rm = TRUE),
  stringsAsFactors = FALSE
)
annot <- annot[!is.na(annot$symbol) & annot$symbol != "", ]
annot <- annot[order(annot$mean_count, decreasing = TRUE), ]
annot <- annot[!duplicated(annot$symbol), ]

expr <- count_mat[annot$idx, , drop = FALSE]
rownames(expr) <- annot$symbol
cat("Symbol-level matrix dim:", dim(expr)[1], "x", dim(expr)[2], "\n")

cat("Computing logCPM...\n")
libsize <- colSums(expr, na.rm = TRUE)
expr_logcpm <- log2(t(t(expr) / pmax(libsize, 1) * 1e6) + 1)

cat("Loading MASLD brown-module genes...\n")
wgcna <- readRDS(file.path(out_dir, "WGCNA_MASLD.rds"))
if (!("gene_colors" %in% names(wgcna))) {
  stop("WGCNA_MASLD.rds missing 'gene_colors'")
}
brown_genes <- names(wgcna$gene_colors)[wgcna$gene_colors == "brown"]
brown_genes <- unique(brown_genes[!is.na(brown_genes) & brown_genes != ""])
brown_in_data <- intersect(brown_genes, rownames(expr_logcpm))

cat("Brown genes in WGCNA:", length(brown_genes), "\n")
cat("Brown genes detected in GSE126848:", length(brown_in_data), "\n")
if (length(brown_in_data) < 20) {
  warning("Low overlap for brown module genes in GSE126848")
}

brown_mat <- expr_logcpm[brown_in_data, , drop = FALSE]
brown_z <- t(scale(t(brown_mat)))
brown_z[is.na(brown_z)] <- 0
brown_mean_z <- colMeans(brown_z)

if (nrow(brown_mat) >= 2) {
  pc <- prcomp(t(brown_mat), center = TRUE, scale. = TRUE)
  brown_me <- pc$x[, 1]
  if (cor(brown_me, brown_mean_z, use = "pairwise.complete.obs") < 0) {
    brown_me <- -brown_me
  }
} else {
  brown_me <- brown_mean_z
}

res_df <- meta %>%
  mutate(
    sample_geo = as.character(sample_geo),
    disease = trimws(disease),
    group4 = case_when(
      grepl("^nash$", disease, ignore.case = TRUE) ~ "NASH",
      grepl("^nafld$|^nafl$", disease, ignore.case = TRUE) ~ "NAFLD",
      grepl("^obese$", disease, ignore.case = TRUE) ~ "Obese",
      grepl("^healthy$", disease, ignore.case = TRUE) ~ "Healthy",
      TRUE ~ "Other"
    ),
    group3 = case_when(
      group4 %in% c("Healthy", "Obese") ~ "Control_nonNAFLD",
      group4 == "NAFLD" ~ "NAFLD",
      group4 == "NASH" ~ "NASH",
      TRUE ~ NA_character_
    ),
    brown_me = brown_me[sample_geo],
    brown_mean_z = brown_mean_z[sample_geo]
  ) %>%
  filter(!is.na(group3))

res_df$group4 <- factor(res_df$group4, levels = c("Healthy", "Obese", "NAFLD", "NASH"))
res_df$group3 <- factor(res_df$group3, levels = c("Control_nonNAFLD", "NAFLD", "NASH"))
res_df$stage_score <- as.numeric(res_df$group3) - 1

summary_df <- res_df %>%
  group_by(group3) %>%
  summarise(
    n = n(),
    mean_brown_me = mean(brown_me, na.rm = TRUE),
    median_brown_me = median(brown_me, na.rm = TRUE),
    sd_brown_me = sd(brown_me, na.rm = TRUE),
    mean_brown_z = mean(brown_mean_z, na.rm = TRUE),
    .groups = "drop"
  )

kw <- kruskal.test(brown_me ~ group3, data = res_df)
sp <- cor.test(res_df$stage_score, res_df$brown_me, method = "spearman", exact = FALSE)
lm_fit <- summary(lm(brown_me ~ stage_score, data = res_df))
pair <- pairwise.wilcox.test(res_df$brown_me, res_df$group3, p.adjust.method = "BH", exact = FALSE)

stats_df <- data.frame(
  metric = c(
    "brown_genes_in_wgcna",
    "brown_genes_detected_in_gse126848",
    "kruskal_p_group3",
    "spearman_rho_stage_vs_brown_me",
    "spearman_p_stage_vs_brown_me",
    "lm_beta_stage_score",
    "lm_p_stage_score"
  ),
  value = c(
    length(brown_genes),
    length(brown_in_data),
    kw$p.value,
    unname(sp$estimate),
    sp$p.value,
    unname(lm_fit$coefficients["stage_score", "Estimate"]),
    unname(lm_fit$coefficients["stage_score", "Pr(>|t|)"])
  )
)

pair_df <- as.data.frame(as.table(pair$p.value), stringsAsFactors = FALSE)
names(pair_df) <- c("groupA", "groupB", "adj_p_bh")
pair_df <- pair_df[!is.na(pair_df$adj_p_bh), ]

write.csv(res_df, file.path(tab_dir, "GSE126848_brown_module_scores.csv"), row.names = FALSE)
write.csv(summary_df, file.path(tab_dir, "GSE126848_brown_module_group_summary.csv"), row.names = FALSE)
write.csv(stats_df, file.path(tab_dir, "GSE126848_brown_module_stats.csv"), row.names = FALSE)
write.csv(pair_df, file.path(tab_dir, "GSE126848_brown_module_pairwise.csv"), row.names = FALSE)

writeLines(
  c(
    "GSE126848 validation note:",
    "- GEO metadata provides disease categories (healthy/obese/NAFLD/NASH).",
    "- No fibrosis-stage variable is present in the series matrix.",
    "- Validation therefore uses ordered disease categories, not fibrosis stage."
  ),
  con = file.path(tab_dir, "GSE126848_validation_note.txt")
)

group_n <- table(res_df$group3)
x_labels <- paste0(
  levels(res_df$group3),
  "\n(n=",
  as.integer(group_n[levels(res_df$group3)]),
  ")"
)

p <- ggplot(res_df, aes(x = group3, y = brown_me, fill = group3)) +
  geom_violin(trim = FALSE, alpha = 0.35, linewidth = 0.3, color = "grey50") +
  geom_boxplot(outlier.shape = NA, alpha = 0.72, width = 0.2, linewidth = 0.35) +
  geom_jitter(width = 0.09, height = 0, size = 1.7, alpha = 0.72, color = "grey20") +
  scale_fill_manual(values = c(
    "Control_nonNAFLD" = "#7AA6D6",
    "NAFLD" = "#F2B880",
    "NASH" = "#DE7B6D"
  )) +
  scale_x_discrete(labels = x_labels) +
  labs(
    title = "GSE126848: external projection of MASLD brown-module score",
    subtitle = paste0(
      "Ordered-category trend: Spearman rho=",
      format(round(unname(sp$estimate), 3), nsmall = 3),
      "; Kruskal p=",
      format(kw$p.value, digits = 3, scientific = TRUE)
    ),
    x = NULL,
    y = "Brown module eigengene-like score (PC1)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 10)
  )

ggsave(
  file.path(fig_dir, "Fig_GSE126848_BrownModule_Group.pdf"),
  p,
  width = 7.2,
  height = 5.2
)

saveRDS(
  list(
    metadata = meta,
    brown_genes = brown_genes,
    brown_genes_detected = brown_in_data,
    scores = res_df,
    summary = summary_df,
    stats = stats_df,
    pairwise = pair_df
  ),
  file.path(out_dir, "GSE126848_brown_validation.rds")
)

cat("\nScript 12 complete.\n")
