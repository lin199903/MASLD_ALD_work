##############################################################
# MASLD-ALD Study
# Script 23: External robustness extension (GSE240729)
# - Independent MASLD fibrosis biopsy RNA-seq cohort
# - Module/signature scoring with prespecified sets
# - Brown-module fibrosis trend + hub-gene direction checks
##############################################################

suppressPackageStartupMessages({
  library(GEOquery)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(edgeR)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

ROOT_DIR <- "."
PROJ_DIR <- "MASLD_ALD"
OUT_DATA <- file.path(PROJ_DIR, "output", "data")
OUT_TAB <- file.path(PROJ_DIR, "output", "tables")
OUT_FIG <- file.path(PROJ_DIR, "output", "figures")
EXT_DIR <- file.path(OUT_DATA, "external", "GSE240729")
COUNT_DIR <- file.path(EXT_DIR, "counts")
SIG_DIR <- file.path(OUT_DATA, "scst_signatures")

dir.create(EXT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(COUNT_DIR, recursive = TRUE, showWarnings = FALSE)

set.seed(1234)
options(timeout = 1200)

message("=== Script 23: GSE240729 external robustness ===")

parse_stage <- function(x) {
  y <- toupper(as.character(x))
  out <- sub(".*(F[0-4]).*", "\\1", y)
  out[!grepl("^F[0-4]$", out)] <- NA_character_
  out
}

load_signature <- function(fname) {
  fp <- file.path(SIG_DIR, fname)
  if (!file.exists(fp)) return(character(0))
  unique(scan(fp, what = "character", quiet = TRUE))
}

score_signature <- function(zexpr, genes) {
  g <- intersect(genes, rownames(zexpr))
  if (length(g) < 10) return(rep(NA_real_, ncol(zexpr)))
  colMeans(zexpr[g, , drop = FALSE], na.rm = TRUE)
}

g <- getGEO("GSE240729", GSEMatrix = TRUE, getGPL = FALSE)
if (length(g) < 1) stop("Failed to load GSE240729.")
obj <- g[[1]]
pd <- pData(obj)

gsm_ids <- as.character(pd$geo_accession)
url_col <- grep("^supplementary_file_1$", colnames(pd), ignore.case = TRUE, value = TRUE)
if (length(url_col) != 1) stop("Could not locate supplementary_file_1 in GSE240729 metadata.")
urls <- as.character(pd[[url_col]])

stage_col <- grep("fibrosisscore", colnames(pd), ignore.case = TRUE, value = TRUE)[1]
if (is.na(stage_col) || is.null(stage_col)) stop("Could not locate fibrosis score column in GSE240729 metadata.")
fib_stage <- parse_stage(pd[[stage_col]])

meta <- data.frame(
  sample = gsm_ids,
  fib_stage = fib_stage,
  stringsAsFactors = FALSE
)
meta$fib_num <- as.numeric(sub("^F", "", meta$fib_stage))
meta <- meta[!is.na(meta$fib_stage), , drop = FALSE]

download_one <- function(u, sample_id) {
  dest <- file.path(COUNT_DIR, paste0(sample_id, ".counts.tsv.gz"))
  if (!file.exists(dest) || file.info(dest)$size == 0) {
    try(download.file(u, destfile = dest, mode = "wb", quiet = TRUE), silent = TRUE)
  }
  if (!file.exists(dest) || file.info(dest)$size == 0) return(NA_character_)
  dest
}

files <- mapply(download_one, urls, gsm_ids, USE.NAMES = FALSE)
ok <- !is.na(files)
if (sum(ok) < 20) stop("Insufficient downloadable count files for GSE240729.")

gsm_ok <- gsm_ids[ok]
files_ok <- files[ok]
meta <- meta[meta$sample %in% gsm_ok, , drop = FALSE]

read_count_file <- function(fp) {
  x <- read.delim(gzfile(fp), header = FALSE, stringsAsFactors = FALSE)
  if (ncol(x) < 2) return(NULL)
  data.frame(gene_id = as.character(x[[1]]), count = as.numeric(x[[2]]), stringsAsFactors = FALSE)
}

lst <- lapply(files_ok, read_count_file)
names(lst) <- gsm_ok
lst <- lst[!vapply(lst, is.null, logical(1))]
if (length(lst) < 20) stop("Too few readable count files after parsing.")

all_genes <- sort(unique(unlist(lapply(lst, function(df) df$gene_id))))
mat <- matrix(0, nrow = length(all_genes), ncol = length(lst), dimnames = list(all_genes, names(lst)))
for (i in seq_along(lst)) {
  df <- lst[[i]]
  idx <- match(df$gene_id, all_genes)
  mat[idx, i] <- df$count
}

ens <- sub("\\..*$", "", rownames(mat))
ann <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(ens),
  keytype = "ENSEMBL",
  columns = c("SYMBOL")
)
ann <- ann[!is.na(ann$SYMBOL) & ann$SYMBOL != "", , drop = FALSE]
ens2sym <- setNames(ann$SYMBOL, ann$ENSEMBL)
sym <- unname(ens2sym[ens])

keep <- !is.na(sym) & sym != ""
mat2 <- mat[keep, , drop = FALSE]
sym2 <- sym[keep]

row_mean <- rowMeans(mat2, na.rm = TRUE)
ord <- order(row_mean, decreasing = TRUE)
mat2 <- mat2[ord, , drop = FALSE]
sym2 <- sym2[ord]
dedup <- !duplicated(sym2)
mat_sym <- mat2[dedup, , drop = FALSE]
rownames(mat_sym) <- sym2[dedup]

common_samples <- intersect(colnames(mat_sym), meta$sample)
mat_sym <- mat_sym[, common_samples, drop = FALSE]
meta <- meta[match(common_samples, meta$sample), , drop = FALSE]

y <- DGEList(counts = mat_sym)
y <- calcNormFactors(y, method = "TMM")
logcpm <- cpm(y, log = TRUE, prior.count = 1)

zexpr <- t(scale(t(logcpm)))
zexpr[is.na(zexpr)] <- 0

sig_brown <- load_signature("BROWN_MODULE_FULL.txt")
sig_shared <- load_signature("SHARED_DEG_COMPONENT.txt")
sig_masld <- load_signature("MASLD_ENRICHED_COMPONENT.txt")
sig_ah <- load_signature("AH_DOMINANT_IMMUNE_COMPONENT.txt")

scores <- data.frame(
  sample = colnames(zexpr),
  brown_score = score_signature(zexpr, sig_brown),
  shared_score = score_signature(zexpr, sig_shared),
  masld_metabolic_score = score_signature(zexpr, sig_masld),
  ah_weighted_immune_score = score_signature(zexpr, sig_ah),
  stringsAsFactors = FALSE
)
scores <- left_join(scores, meta, by = "sample")

if (!all(is.na(scores$brown_score))) {
  ct <- suppressWarnings(cor.test(scores$brown_score, scores$fib_num, method = "spearman", exact = FALSE))
  brown_rho <- unname(ct$estimate)
  brown_p <- ct$p.value
} else {
  brown_rho <- NA_real_
  brown_p <- NA_real_
}

kw <- kruskal.test(brown_score ~ fib_stage, data = scores)

hub_genes <- c("AQP1", "LTBP2", "EFEMP1", "TREM2", "AKR1B10", "IL10RA", "IL6R")
hub_df <- lapply(hub_genes, function(gx) {
  if (!(gx %in% rownames(logcpm))) {
    data.frame(gene = gx, rho = NA_real_, p = NA_real_, delta_F34_vs_F01 = NA_real_)
  } else {
    v <- as.numeric(logcpm[gx, scores$sample])
    ctg <- suppressWarnings(cor.test(v, scores$fib_num, method = "spearman", exact = FALSE))
    hi <- scores$fib_stage %in% c("F3", "F4")
    lo <- scores$fib_stage %in% c("F0", "F1")
    delta <- mean(v[hi], na.rm = TRUE) - mean(v[lo], na.rm = TRUE)
    data.frame(gene = gx, rho = unname(ctg$estimate), p = ctg$p.value, delta_F34_vs_F01 = delta)
  }
}) %>% bind_rows()
hub_df$p_adj <- p.adjust(hub_df$p, method = "BH")
hub_df$direction <- ifelse(is.na(hub_df$rho), "NA", ifelse(hub_df$rho >= 0, "Positive", "Negative"))

trend_df <- scores %>%
  select(sample, fib_stage, brown_score, shared_score, masld_metabolic_score, ah_weighted_immune_score) %>%
  tidyr::pivot_longer(
    cols = c(brown_score, shared_score, masld_metabolic_score, ah_weighted_immune_score),
    names_to = "signature",
    values_to = "score"
  ) %>%
  group_by(fib_stage, signature) %>%
  summarize(median_score = median(score, na.rm = TRUE), .groups = "drop")

trend_df$signature <- factor(
  trend_df$signature,
  levels = c("brown_score", "shared_score", "masld_metabolic_score", "ah_weighted_immune_score"),
  labels = c("Brown module", "Shared DEG set", "MASLD-enriched metabolic", "AH-weighted immune")
)

scores$fib_stage <- factor(scores$fib_stage, levels = c("F0", "F1", "F2", "F3", "F4"))
trend_df$fib_stage <- factor(trend_df$fib_stage, levels = c("F0", "F1", "F2", "F3", "F4"))

pA <- ggplot(scores, aes(x = fib_stage, y = brown_score)) +
  geom_boxplot(fill = "#b08d57", alpha = 0.65, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1.6, alpha = 0.7, color = "#4d3a1f") +
  labs(
    title = "A  Brown-module score across fibrosis stages (GSE240729)",
    x = "Fibrosis stage",
    y = "Brown-module score (z-mean)"
  ) +
  annotate(
    "text",
    x = 4.6,
    y = max(scores$brown_score, na.rm = TRUE),
    hjust = 1,
    vjust = 1.2,
    label = paste0(
      "Spearman \u03c1=", sprintf("%.2f", brown_rho),
      "\nP=", formatC(brown_p, format = "e", digits = 2),
      "\nKruskal-Wallis P=", formatC(kw$p.value, format = "e", digits = 2)
    ),
    size = 3.1
  ) +
  theme_classic(base_size = 10.5)

pB <- ggplot(trend_df, aes(x = fib_stage, y = median_score, color = signature, group = signature)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_color_manual(values = c("#7f5d2a", "#4d4d4d", "#1f77b4", "#d95f02")) +
  labs(
    title = "B  Prespecified signature trends across fibrosis stages",
    x = "Fibrosis stage",
    y = "Median signature score",
    color = NULL
  ) +
  theme_classic(base_size = 10.5) +
  theme(legend.position = "bottom")

pC <- ggplot(hub_df, aes(x = rho, y = reorder(gene, rho), color = direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey65", linewidth = 0.4) +
  geom_point(size = 2.3) +
  geom_text(
    aes(label = ifelse(is.na(p_adj), "NA", paste0("FDR=", formatC(p_adj, format = "e", digits = 1)))),
    hjust = -0.05, size = 2.8, color = "black"
  ) +
  scale_color_manual(values = c("Positive" = "#1f77b4", "Negative" = "#d95f02", "NA" = "grey60")) +
  labs(
    title = "C  Hub-gene directionality vs fibrosis burden",
    x = "Spearman \u03c1 (expression vs fibrosis stage)",
    y = NULL
  ) +
  xlim(min(hub_df$rho, na.rm = TRUE) - 0.12, max(hub_df$rho, na.rm = TRUE) + 0.30) +
  theme_classic(base_size = 10.5) +
  theme(legend.position = "none")

fig <- (pA | pB) / pC + plot_layout(heights = c(1, 0.95))
ggsave(
  filename = file.path(OUT_FIG, "Fig11_ExternalRobustness_GSE240729.pdf"),
  plot = fig,
  width = 11,
  height = 8.2
)

write_csv(meta, file.path(EXT_DIR, "GSE240729_metadata_clean.csv"))
write_csv(scores, file.path(EXT_DIR, "GSE240729_signature_scores.csv"))
write_csv(hub_df, file.path(OUT_TAB, "GSE240729_hub_directionality.csv"))
write_csv(trend_df, file.path(OUT_TAB, "GSE240729_signature_trend_by_stage.csv"))
saveRDS(logcpm, file.path(EXT_DIR, "GSE240729_logCPM_geneSymbol.rds"))

summary_tbl <- data.frame(
  metric = c(
    "n_samples_with_counts",
    "n_samples_with_stage",
    "brown_spearman_rho",
    "brown_spearman_p",
    "brown_kruskal_p"
  ),
  value = c(
    ncol(logcpm),
    nrow(scores),
    brown_rho,
    brown_p,
    kw$p.value
  ),
  stringsAsFactors = FALSE
)
write_csv(summary_tbl, file.path(OUT_TAB, "GSE240729_external_robustness_summary.csv"))

writeLines(
  c(
    "GSE240729 external robustness summary:",
    paste0("- Samples with downloaded count files: ", ncol(logcpm)),
    paste0("- Stage-annotated samples included: ", nrow(scores)),
    paste0("- Brown score Spearman rho (vs fibrosis stage): ", sprintf("%.3f", brown_rho)),
    paste0("- Brown score Spearman p: ", formatC(brown_p, format = "e", digits = 3)),
    paste0("- Brown score Kruskal-Wallis p: ", formatC(kw$p.value, format = "e", digits = 3)),
    "- Interpretation boundary: module-level and hub-level external support in an independent MASLD fibrosis biopsy cohort; not full architectural replication."
  ),
  con = file.path(OUT_TAB, "GSE240729_external_robustness_audit.txt")
)

message("Saved: Fig11_ExternalRobustness_GSE240729.pdf")
message("Saved: GSE240729 external robustness tables and audit.")
message("=== Script 23 complete ===")
