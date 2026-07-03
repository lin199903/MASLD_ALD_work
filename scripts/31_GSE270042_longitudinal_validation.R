##############################################################
# MASLD-ALD Study
# Script 31: GSE270042 longitudinal AH validation
# - Process paired liver RNA-seq from the ISAIAH trial cohort
# - Test whether the preserved brown module contracts over 28 days
# - Summarize paired hub-gene behavior and module-level directionality
##############################################################

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

ROOT_DIR <- "."
PROJ_DIR <- "MASLD_ALD"

OUT_DATA <- file.path(PROJ_DIR, "output", "data")
OUT_TAB  <- file.path(PROJ_DIR, "output", "tables")
OUT_FIG  <- file.path(PROJ_DIR, "output", "figures")
EXT_DIR  <- file.path(OUT_DATA, "external")
GSE270043_DIR <- file.path(EXT_DIR, "GSE270043")
PROBE_DIR <- file.path(EXT_DIR, "geo_probe")

dir.create(OUT_TAB, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(GSE270043_DIR, recursive = TRUE, showWarnings = FALSE)

set.seed(1234)
options(timeout = 1200)

message("=== Script 31: GSE270042 longitudinal AH validation ===")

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
  keep <- rowSums(cpm(y) > 1) >= max(2, ceiling(0.1 * ncol(mat)))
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

compute_paired_summary <- function(df, value_col = "value", label = "Overall") {
  wide <- df %>%
    select(patient_id, treatment, timepoint, value = all_of(value_col)) %>%
    distinct() %>%
    pivot_wider(names_from = timepoint, values_from = value) %>%
    filter(!is.na(d0) & !is.na(d28))

  if (nrow(wide) < 3) {
    return(data.frame(
      analysis_group = label,
      n_pairs = nrow(wide),
      median_d0 = NA_real_,
      median_d28 = NA_real_,
      median_delta = NA_real_,
      p_value = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  wt <- suppressWarnings(wilcox.test(wide$d28, wide$d0, paired = TRUE, exact = FALSE))
  data.frame(
    analysis_group = label,
    n_pairs = nrow(wide),
    median_d0 = median(wide$d0, na.rm = TRUE),
    median_d28 = median(wide$d28, na.rm = TRUE),
    median_delta = median(wide$d28 - wide$d0, na.rm = TRUE),
    p_value = wt$p.value,
    stringsAsFactors = FALSE
  )
}

run_paired_limma <- function(expr, meta) {
  stopifnot(all(colnames(expr) == meta$sample_key))
  meta <- meta %>%
    mutate(
      patient_id = factor(patient_id),
      timepoint = factor(timepoint, levels = c("d0", "d28"))
    )
  design <- model.matrix(~ patient_id + timepoint, data = meta)
  fit <- lmFit(expr, design)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = "timepointd28", number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  tt
}

extract_hub_summary <- function(tt, hub_genes, label) {
  tt %>%
    filter(gene %in% hub_genes) %>%
    transmute(
      analysis_group = label,
      gene,
      logFC,
      P.Value,
      adj.P.Val
    )
}

summarize_direction <- function(tt, ref_df, gene_set, label, gene_set_label) {
  cmp <- tt %>%
    select(gene, logFC_long = logFC, adj.P.Val) %>%
    inner_join(ref_df %>% select(gene, logFC_ref = logFC), by = "gene") %>%
    filter(gene %in% gene_set)

  data.frame(
    gene_set = gene_set_label,
    analysis_group = label,
    n_genes = nrow(cmp),
    pct_negative_longitudinal = mean(cmp$logFC_long < 0, na.rm = TRUE),
    pct_resolution_concordant = mean(sign(cmp$logFC_ref) == -sign(cmp$logFC_long), na.rm = TRUE),
    median_longitudinal_logFC = median(cmp$logFC_long, na.rm = TRUE),
    brown_fdr_lt_0_05 = mean(cmp$adj.P.Val < 0.05, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

counts_file <- file.path(PROBE_DIR, "GSE270042_ISAIAH_genes_counts_matrix.tsv.gz")
meta_file <- file.path(GSE270043_DIR, "GSE270043_liver_metadata_curated.csv")

if (!file.exists(counts_file)) stop("Missing GSE270042 counts matrix.")
if (!file.exists(meta_file)) stop("Missing curated GSE270043 metadata.")

raw_counts <- read_tsv(counts_file, show_col_types = FALSE)
gene_labels <- raw_counts[[1]]
gene_symbols <- sub("^[^_]+_", "", gene_labels)
mat <- as.matrix(raw_counts[, -1, drop = FALSE])
storage.mode(mat) <- "numeric"
mat <- dedup_symbol_matrix(mat, gene_symbols)
expr <- logcpm_from_counts(mat)

meta <- read_csv(meta_file, show_col_types = FALSE) %>%
  mutate(
    sample_key = paste0(patient_id, "_", timepoint)
  ) %>%
  filter(sample_key %in% colnames(expr))

expr <- expr[, meta$sample_key, drop = FALSE]
stopifnot(all(colnames(expr) == meta$sample_key))

paired_meta <- meta %>%
  filter(paired_status == "paired_d0_d28") %>%
  group_by(patient_id) %>%
  filter(n_distinct(timepoint) == 2) %>%
  ungroup() %>%
  arrange(treatment, patient_id, timepoint)

expr_paired <- expr[, paired_meta$sample_key, drop = FALSE]
stopifnot(all(colnames(expr_paired) == paired_meta$sample_key))

write_csv(meta, file.path(GSE270043_DIR, "GSE270042_metadata_aligned.csv"))
write_csv(paired_meta, file.path(GSE270043_DIR, "GSE270042_metadata_paired.csv"))
saveRDS(expr_paired, file.path(GSE270043_DIR, "GSE270042_logCPM_geneSymbol_paired.rds"))

brown_genes <- unique(scan(file.path(OUT_DATA, "scst_signatures", "BROWN_MODULE_FULL.txt"),
                          what = "character", quiet = TRUE))
hub_genes <- c("AQP1", "LTBP2", "EFEMP1", "TREM2", "AKR1B10")

deg_res <- readRDS(file.path(OUT_DATA, "DEG_results.rds"))
brown_core_genes <- intersect(brown_genes, deg_res$shared)
ref_ald <- deg_res$ald$full %>%
  filter(contrast == "ALD_AH") %>%
  select(gene, logFC, adj.P.Val)

zexpr <- scale_rows(expr_paired)
score_df <- paired_meta %>%
  transmute(
    sample = sample,
    sample_key,
    patient_id,
    treatment,
    timepoint,
    brown_full_score = score_signature(zexpr, brown_genes),
    brown_shared_core_score = score_signature(zexpr, brown_core_genes)
  )

score_long <- bind_rows(
  score_df %>%
    transmute(patient_id, treatment, timepoint,
              signature = "Full brown module",
              score = brown_full_score),
  score_df %>%
    transmute(patient_id, treatment, timepoint,
              signature = "Shared brown core (28 genes)",
              score = brown_shared_core_score)
)

summarize_signature <- function(score_data, signature_name, label, treatment_name = NULL) {
  sub <- score_data %>% filter(signature == signature_name)
  if (!is.null(treatment_name)) {
    sub <- sub %>% filter(treatment == treatment_name)
  }
  out <- compute_paired_summary(sub, "score", label)
  out$signature <- signature_name
  out
}

score_summaries <- bind_rows(
  summarize_signature(score_long, "Full brown module", "Overall"),
  summarize_signature(score_long, "Full brown module", "Placebo", "Placebo"),
  summarize_signature(score_long, "Full brown module", "Canakinumab", "Canakinumab"),
  summarize_signature(score_long, "Shared brown core (28 genes)", "Overall"),
  summarize_signature(score_long, "Shared brown core (28 genes)", "Placebo", "Placebo"),
  summarize_signature(score_long, "Shared brown core (28 genes)", "Canakinumab", "Canakinumab")
)

fit_overall <- run_paired_limma(expr_paired, paired_meta)
fit_placebo <- run_paired_limma(
  expr_paired[, paired_meta$treatment == "Placebo", drop = FALSE],
  paired_meta %>% filter(treatment == "Placebo")
)
fit_canakinumab <- run_paired_limma(
  expr_paired[, paired_meta$treatment == "Canakinumab", drop = FALSE],
  paired_meta %>% filter(treatment == "Canakinumab")
)

hub_summary <- bind_rows(
  extract_hub_summary(fit_overall, hub_genes, "Overall"),
  extract_hub_summary(fit_placebo, hub_genes, "Placebo"),
  extract_hub_summary(fit_canakinumab, hub_genes, "Canakinumab")
) %>%
  mutate(significant = adj.P.Val < 0.05)

direction_summary <- bind_rows(
  summarize_direction(fit_overall, ref_ald, brown_genes, "Overall", "Full brown module"),
  summarize_direction(fit_placebo, ref_ald, brown_genes, "Placebo", "Full brown module"),
  summarize_direction(fit_canakinumab, ref_ald, brown_genes, "Canakinumab", "Full brown module"),
  summarize_direction(fit_overall, ref_ald, brown_core_genes, "Overall", "Shared brown core (28 genes)"),
  summarize_direction(fit_placebo, ref_ald, brown_core_genes, "Placebo", "Shared brown core (28 genes)"),
  summarize_direction(fit_canakinumab, ref_ald, brown_core_genes, "Canakinumab", "Shared brown core (28 genes)")
)

patient_score_wide <- score_long %>%
  pivot_wider(names_from = timepoint, values_from = score) %>%
  mutate(delta_d28_minus_d0 = d28 - d0)

write_csv(score_df, file.path(OUT_TAB, "GSE270042_longitudinal_brown_scores_by_sample.csv"))
write_csv(patient_score_wide, file.path(OUT_TAB, "GSE270042_longitudinal_brown_scores_by_patient.csv"))
write_csv(score_summaries, file.path(OUT_TAB, "GSE270042_longitudinal_score_summary.csv"))
write_csv(hub_summary, file.path(OUT_TAB, "GSE270042_longitudinal_hub_summary.csv"))
write_csv(direction_summary, file.path(OUT_TAB, "GSE270042_longitudinal_brown_direction_summary.csv"))

# Figure assembly
score_plot_df <- bind_rows(
  score_df %>%
    transmute(patient_id, treatment, timepoint,
              brown_score = brown_shared_core_score,
              analysis_group = "Overall"),
  score_df %>%
    filter(treatment == "Placebo") %>%
    transmute(patient_id, treatment, timepoint,
              brown_score = brown_shared_core_score,
              analysis_group = "Placebo"),
  score_df %>%
    filter(treatment == "Canakinumab") %>%
    transmute(patient_id, treatment, timepoint,
              brown_score = brown_shared_core_score,
              analysis_group = "Canakinumab")
) %>%
  mutate(
    analysis_group = factor(analysis_group, levels = c("Overall", "Placebo", "Canakinumab")),
    timepoint = factor(timepoint, levels = c("d0", "d28"))
  )

score_annot <- score_summaries %>%
  filter(signature == "Shared brown core (28 genes)") %>%
  left_join(
    score_plot_df %>%
      group_by(analysis_group) %>%
      summarize(y = max(brown_score, na.rm = TRUE), .groups = "drop"),
    by = "analysis_group"
  ) %>%
  mutate(
    label = paste0(
      analysis_group, "\n",
      "n=", n_pairs, ", P=",
      formatC(p_value, format = "e", digits = 2)
    )
  )

score_medians <- score_plot_df %>%
  group_by(analysis_group, timepoint) %>%
  summarize(brown_score = median(brown_score, na.rm = TRUE), .groups = "drop")

pA <- ggplot(score_plot_df, aes(x = timepoint, y = brown_score, group = patient_id, color = treatment)) +
  geom_line(alpha = 0.28, linewidth = 0.45) +
  geom_point(alpha = 0.82, size = 1.5) +
  geom_line(
    data = score_medians,
    aes(x = timepoint, y = brown_score, group = 1),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 1
  ) +
  geom_point(
    data = score_medians,
    aes(x = timepoint, y = brown_score),
    inherit.aes = FALSE,
    color = "black",
    size = 2.2
  ) +
  facet_wrap(~ analysis_group, nrow = 1) +
  geom_text(
    data = score_annot,
    aes(x = 1.03, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.1,
    size = 3
  ) +
  scale_color_manual(values = c("Placebo" = "#9c6644", "Canakinumab" = "#2a6f97")) +
  labs(
    title = "A  The shared brown-core score contracts over 28-day follow-up in paired AH liver biopsies",
    x = NULL,
    y = "Shared brown-core score (z-mean)",
    color = NULL
  ) +
  theme_classic(base_size = 10.5) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "top"
  )

hub_plot_df <- hub_summary %>%
  mutate(
    analysis_group = factor(analysis_group, levels = c("Overall", "Placebo", "Canakinumab")),
    gene = factor(gene, levels = hub_genes)
  )

pB <- ggplot(hub_plot_df, aes(x = gene, y = analysis_group, fill = logFC)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_point(
    aes(size = pmax(-log10(adj.P.Val), 0)),
    shape = 21,
    fill = "white",
    color = "black",
    stroke = 0.3
  ) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
  scale_size_continuous(range = c(1.2, 5.0)) +
  labs(
    title = "B  Prespecified hub genes show paired d28-vs-d0 contraction",
    x = NULL,
    y = NULL,
    fill = "logFC\n(d28-d0)",
    size = expression(-log[10]("FDR"))
  ) +
  theme_minimal(base_size = 10.5) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

summary_tile_df <- score_summaries %>%
  mutate(
    signature = factor(signature, levels = c("Full brown module", "Shared brown core (28 genes)")),
    analysis_group = factor(analysis_group, levels = c("Overall", "Placebo", "Canakinumab")),
    neglog10p = pmax(-log10(p_value), 0)
  )

pC <- ggplot(summary_tile_df, aes(x = analysis_group, y = signature, fill = median_delta)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_point(
    aes(size = neglog10p),
    shape = 21,
    fill = "white",
    color = "black",
    stroke = 0.3
  ) +
  geom_text(
    aes(label = paste0("P=", formatC(p_value, format = "e", digits = 1))),
    size = 2.7,
    vjust = 1.85
  ) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
  scale_size_continuous(range = c(1.2, 5.0)) +
  labs(
    title = "C  Score-level longitudinal support is strongest in the disease-active brown-core subset",
    subtitle = "Fill: median d28-d0 change; point size: paired Wilcoxon signal strength",
    x = NULL,
    y = NULL,
    fill = "Median\n(d28-d0)",
    size = expression(-log[10]("P"))
  ) +
  theme_minimal(base_size = 10.5) +
  theme(panel.grid = element_blank())

fig <- pA / (pB | pC) + plot_layout(heights = c(1.05, 1))
ggsave(
  file.path(OUT_FIG, "FigS9_GSE270042_Longitudinal_AH_Validation.pdf"),
  fig,
  width = 11.5,
  height = 8.7
)

audit_lines <- c(
  "GSE270042 longitudinal AH validation summary:",
  paste0(
    "- Paired liver biopsies analyzed: ",
    n_distinct(paired_meta$patient_id),
    " patients (Placebo ",
    n_distinct(paired_meta$patient_id[paired_meta$treatment == 'Placebo']),
    "; Canakinumab ",
    n_distinct(paired_meta$patient_id[paired_meta$treatment == 'Canakinumab']),
    ")."
  ),
  paste0(
    "- Full brown-module paired d28-vs-d0 p-values: ",
    paste0(
      score_summaries$analysis_group[score_summaries$signature == "Full brown module"], "=",
      formatC(score_summaries$p_value[score_summaries$signature == "Full brown module"], format = "e", digits = 2),
      collapse = "; "
    )
  ),
  paste0(
    "- Shared brown-core paired d28-vs-d0 p-values: ",
    paste0(
      score_summaries$analysis_group[score_summaries$signature == "Shared brown core (28 genes)"], "=",
      formatC(score_summaries$p_value[score_summaries$signature == "Shared brown core (28 genes)"], format = "e", digits = 2),
      collapse = "; "
    )
  ),
  paste0(
    "- Hub genes with negative overall d28-vs-d0 logFC: ",
    paste(sort(hub_summary$gene[hub_summary$analysis_group == "Overall" & hub_summary$logFC < 0]), collapse = ", ")
  ),
  paste0(
    "- Brown-gene resolution-concordant directionality (full/core overall): ",
    paste0(
      sprintf("%.1f%%", 100 * direction_summary$pct_resolution_concordant[
        direction_summary$gene_set == "Full brown module" &
          direction_summary$analysis_group == "Overall"
      ]),
      " / ",
      sprintf("%.1f%%", 100 * direction_summary$pct_resolution_concordant[
        direction_summary$gene_set == "Shared brown core (28 genes)" &
          direction_summary$analysis_group == "Overall"
      ])
    )
  ),
  "- Interpretation boundary: this longitudinal cohort supports contraction of the shared fibrosis-centered program during short-term AH follow-up, but it lacks healthy controls and therefore complements rather than replaces the primary case-control architecture."
)
writeLines(audit_lines, con = file.path(OUT_TAB, "GSE270042_longitudinal_audit.txt"))

paragraph_lines <- c(
  paste0(
    "In a paired longitudinal AH liver RNA-seq cohort from the ISAIAH trial (GSE270042; ",
    n_distinct(paired_meta$patient_id),
    " patients with matched d0 and d28 biopsies), the full brown-module score showed directional contraction over 28-day follow-up (overall paired Wilcoxon P=",
    formatC(score_summaries$p_value[
      score_summaries$signature == 'Full brown module' &
        score_summaries$analysis_group == 'Overall'
    ], format = 'e', digits = 2),
    "), whereas the 28-gene shared brown-core subset contracted more clearly (overall P=",
    formatC(score_summaries$p_value[
      score_summaries$signature == 'Shared brown core (28 genes)' &
        score_summaries$analysis_group == 'Overall'
    ], format = 'e', digits = 2),
    "; placebo P=",
    formatC(score_summaries$p_value[
      score_summaries$signature == 'Shared brown core (28 genes)' &
        score_summaries$analysis_group == 'Placebo'
    ], format = 'e', digits = 2),
    "; canakinumab P=",
    formatC(score_summaries$p_value[
      score_summaries$signature == 'Shared brown core (28 genes)' &
        score_summaries$analysis_group == 'Canakinumab'
    ], format = 'e', digits = 2),
    ")."
  ),
  paste0(
    "The prespecified genes ",
    paste(hub_genes, collapse = ", "),
    " showed predominantly negative d28-vs-d0 coefficients in the overall paired analysis, with ",
    sum(hub_summary$analysis_group == "Overall" & hub_summary$logFC < 0),
    " of 5 genes moving downward."
  ),
  paste0(
    "At the module level, ",
    sprintf("%.1f%%", 100 * direction_summary$pct_resolution_concordant[
      direction_summary$gene_set == 'Shared brown core (28 genes)' &
        direction_summary$analysis_group == 'Overall'
    ]),
    " of shared brown-core genes moved opposite to their discovery AH-vs-control direction, supporting directional longitudinal coherence of the principal shared signal."
  )
)
writeLines(paragraph_lines, con = file.path(OUT_TAB, "GSE270042_longitudinal_paragraph_ready.txt"))

saveRDS(
  list(
    metadata = paired_meta,
    scores = score_df,
    score_summary = score_summaries,
    hub_summary = hub_summary,
    direction_summary = direction_summary,
    limma = list(
      overall = fit_overall,
      placebo = fit_placebo,
      canakinumab = fit_canakinumab
    )
  ),
  file.path(GSE270043_DIR, "GSE270042_longitudinal_validation_results.rds")
)

message("Saved: FigS9_GSE270042_Longitudinal_AH_Validation.pdf")
message("Saved: GSE270042 longitudinal summary tables and audit.")
message("=== Script 31 complete ===")
