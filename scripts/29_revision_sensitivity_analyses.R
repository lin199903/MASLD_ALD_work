##############################################################
# MASLD-ALD Study
# Script 29: Revision-oriented sensitivity analyses
#   1) DEG threshold sensitivity (FC >= 1.2 vs 1.5)
#   2) Small-sample module-preservation sensitivity in ALD
##############################################################

ROOT <- "MASLD_ALD"

suppressPackageStartupMessages({
  library(WGCNA)
  library(limma)
  library(dplyr)
  library(ggplot2)
  library(readr)
})

options(stringsAsFactors = FALSE)
allowWGCNAThreads(nThreads = 4)

OUT_DIR <- file.path(ROOT, "output", "revision_sensitivity")
FIG_DIR <- file.path(OUT_DIR, "figures")
TAB_DIR <- file.path(OUT_DIR, "tables")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

N_PERM_SMALLN <- 10

extract_zsummary <- function(mp_obj, module = "brown") {
  z_obj <- mp_obj$preservation$Z$ref.MASLD$inColumnsAlsoPresentIn.ALD
  z_col <- grep("Zsummary", colnames(z_obj), value = TRUE)[1]
  as.numeric(z_obj[module, z_col])
}

run_binary_limma <- function(expr, groups, case_label, control_label = "Control",
                             fc_thr = 1.2, fdr_thr = 0.05) {
  groups <- factor(groups, levels = c(control_label, case_label))
  design <- model.matrix(~ groups)
  fit <- eBayes(lmFit(expr, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
  tt$gene <- rownames(tt)
  tt$sig <- tt$adj.P.Val < fdr_thr & abs(tt$logFC) >= log2(fc_thr)
  tt
}

get_shared_direction <- function(masld_deg, ald_deg) {
  shared <- intersect(masld_deg$gene[masld_deg$sig], ald_deg$gene[ald_deg$sig])
  shared_fc <- masld_deg %>%
    filter(gene %in% shared) %>%
    select(gene, logFC_MASLD = logFC) %>%
    inner_join(
      ald_deg %>%
        filter(gene %in% shared) %>%
        select(gene, logFC_ALD = logFC),
      by = "gene"
    ) %>%
    mutate(
      direction = case_when(
        logFC_MASLD > 0 & logFC_ALD > 0 ~ "Both_Up",
        logFC_MASLD < 0 & logFC_ALD < 0 ~ "Both_Down",
        TRUE ~ "Discordant"
      ),
      direction_consistent = direction != "Discordant"
    )
  list(shared = shared, shared_fc = shared_fc)
}

run_preservation_once <- function(ref_data, ref_colors, test_data, seed = 42,
                                  n_permutations = 30) {
  mp <- modulePreservation(
    multiData = list(
      MASLD = list(data = ref_data),
      ALD = list(data = test_data)
    ),
    multiColor = list(MASLD = ref_colors),
    dataIsExpr = TRUE,
    referenceNetworks = 1,
    testNetworks = 2,
    nPermutations = n_permutations,
    randomSeed = seed,
    verbose = 0
  )
  extract_zsummary(mp, module = "brown")
}

message("Loading inputs...")
masld_obj <- readRDS(file.path(ROOT, "output", "data", "GSE135251_MASLD_prepared.rds"))
ald_obj <- readRDS(file.path(ROOT, "output", "data", "GSE28619_processed.rds"))
wgcna_masld <- readRDS(file.path(ROOT, "output", "data", "WGCNA_MASLD.rds"))
wgcna_ald <- readRDS(file.path(ROOT, "output", "data", "WGCNA_ALD.rds"))

expr_masld <- as.matrix(masld_obj$expr)
if (max(expr_masld, na.rm = TRUE) > 50) expr_masld <- log2(expr_masld + 1)
expr_ald <- as.matrix(ald_obj$expr)

masld_groups <- ifelse(tolower(masld_obj$pdata$analysis_group) == "control", "Control", "MASLD")
ald_groups <- ald_obj$pdata$group

brown_genes <- names(wgcna_masld$gene_colors[wgcna_masld$gene_colors == "brown"])
hub_genes <- c("AQP1", "LTBP2", "EFEMP1")

message("Running DEG threshold sensitivity...")
fc_thresholds <- c(1.2, 1.5)
deg_summary_list <- list()
shared_detail_list <- list()

for (fc in fc_thresholds) {
  masld_deg <- run_binary_limma(expr_masld, masld_groups, case_label = "MASLD", fc_thr = fc)
  ald_deg <- run_binary_limma(expr_ald, ald_groups, case_label = "ALD_AH", fc_thr = fc)
  shared_obj <- get_shared_direction(masld_deg, ald_deg)
  shared <- shared_obj$shared
  shared_fc <- shared_obj$shared_fc

  deg_summary_list[[as.character(fc)]] <- tibble(
    fc_threshold = fc,
    masld_deg_n = sum(masld_deg$sig),
    ald_deg_n = sum(ald_deg$sig),
    shared_deg_n = length(shared),
    both_up_n = sum(shared_fc$direction == "Both_Up"),
    both_down_n = sum(shared_fc$direction == "Both_Down"),
    discordant_n = sum(shared_fc$direction == "Discordant"),
    direction_consistent_pct = ifelse(nrow(shared_fc) == 0, NA_real_,
                                      100 * mean(shared_fc$direction_consistent)),
    brown_genes_shared_n = sum(shared %in% brown_genes),
    brown_shared_pct_of_module = 100 * sum(shared %in% brown_genes) / length(brown_genes),
    hub_AQP1_shared = "AQP1" %in% shared,
    hub_LTBP2_shared = "LTBP2" %in% shared,
    hub_EFEMP1_shared = "EFEMP1" %in% shared
  )

  shared_detail_list[[as.character(fc)]] <- tibble(
    fc_threshold = fc,
    gene = shared_fc$gene,
    logFC_MASLD = shared_fc$logFC_MASLD,
    logFC_ALD = shared_fc$logFC_ALD,
    direction = shared_fc$direction,
    in_brown_module = shared_fc$gene %in% brown_genes,
    is_priority_hub = shared_fc$gene %in% hub_genes
  )
}

deg_summary <- bind_rows(deg_summary_list)
shared_detail <- bind_rows(shared_detail_list)

write_csv(deg_summary, file.path(TAB_DIR, "DEG_threshold_sensitivity_summary.csv"))
write_csv(shared_detail, file.path(TAB_DIR, "DEG_threshold_sensitivity_shared_genes.csv"))

message("Running ALD small-sample preservation sensitivity...")
common_genes <- intersect(colnames(wgcna_masld$datExpr), colnames(wgcna_ald$datExpr))
ref_data <- wgcna_masld$datExpr[, common_genes, drop = FALSE]
ref_colors <- wgcna_masld$gene_colors[common_genes]
ald_data <- wgcna_ald$datExpr[, common_genes, drop = FALSE]
ald_pdata <- ald_obj$pdata[rownames(ald_data), , drop = FALSE]

ah_samples <- rownames(ald_pdata)[ald_pdata$group == "ALD_AH"]
control_samples <- rownames(ald_pdata)[ald_pdata$group == "Control"]

scenario_grid <- tibble(
  scenario = c("full_data", "drop_1_AH", "drop_2_AH", "drop_3_AH", "bootstrap_within_group"),
  iterations = c(1, 5, 5, 5, 5)
)

smalln_results <- list()

for (i in seq_len(nrow(scenario_grid))) {
  scenario <- scenario_grid$scenario[i]
  n_iter <- scenario_grid$iterations[i]
  message("  Scenario: ", scenario, " (", n_iter, " iteration(s))")

  for (iter in seq_len(n_iter)) {
    seed <- 1000 + i * 100 + iter

    if (scenario == "full_data") {
      test_data <- ald_data[c(control_samples, ah_samples), , drop = FALSE]
    } else if (scenario %in% c("drop_1_AH", "drop_2_AH", "drop_3_AH")) {
      n_drop <- as.integer(gsub("drop_|_AH", "", scenario))
      kept_ah <- sort(sample(ah_samples, size = length(ah_samples) - n_drop, replace = FALSE))
      test_data <- ald_data[c(control_samples, kept_ah), , drop = FALSE]
    } else if (scenario == "bootstrap_within_group") {
      boot_ctrl <- sample(control_samples, size = length(control_samples), replace = TRUE)
      boot_ah <- sample(ah_samples, size = length(ah_samples), replace = TRUE)
      test_data <- ald_data[c(boot_ctrl, boot_ah), , drop = FALSE]
      rownames(test_data) <- c(
        paste0("CTRL_boot_", seq_along(boot_ctrl)),
        paste0("AH_boot_", seq_along(boot_ah))
      )
    } else {
      stop("Unknown scenario: ", scenario)
    }

    brown_z <- run_preservation_once(
      ref_data = ref_data,
      ref_colors = ref_colors,
      test_data = test_data,
      seed = seed,
      n_permutations = N_PERM_SMALLN
    )

    smalln_results[[length(smalln_results) + 1]] <- tibble(
      scenario = scenario,
      iteration = iter,
      n_controls = if (scenario == "bootstrap_within_group") length(control_samples) else sum(grepl("^GSM", rownames(test_data)[seq_len(nrow(test_data))]) & rownames(test_data) %in% control_samples),
      n_ah = if (scenario == "bootstrap_within_group") length(ah_samples) else sum(grepl("^GSM", rownames(test_data)[seq_len(nrow(test_data))]) & rownames(test_data) %in% ah_samples),
      n_total = nrow(test_data),
      common_genes_n = ncol(test_data),
      brown_zsummary = brown_z
    )
  }

  write_csv(bind_rows(smalln_results),
            file.path(TAB_DIR, "ALD_smallN_brown_preservation_iterations_partial.csv"))
}

smalln_results_df <- bind_rows(smalln_results)
smalln_summary <- smalln_results_df %>%
  group_by(scenario) %>%
  summarise(
    iterations = n(),
    median_brown_z = median(brown_zsummary, na.rm = TRUE),
    iqr_brown_z = IQR(brown_zsummary, na.rm = TRUE),
    min_brown_z = min(brown_zsummary, na.rm = TRUE),
    max_brown_z = max(brown_zsummary, na.rm = TRUE),
    prop_z_gt_2 = mean(brown_zsummary > 2, na.rm = TRUE),
    prop_z_gt_10 = mean(brown_zsummary > 10, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(smalln_results_df, file.path(TAB_DIR, "ALD_smallN_brown_preservation_iterations.csv"))
write_csv(smalln_summary, file.path(TAB_DIR, "ALD_smallN_brown_preservation_summary.csv"))

plot_df <- smalln_results_df %>%
  mutate(
    scenario = factor(
      scenario,
      levels = c("full_data", "drop_1_AH", "drop_2_AH", "drop_3_AH", "bootstrap_within_group"),
      labels = c("Full (15 AH + 7 Ctrl)", "Drop 1 AH", "Drop 2 AH", "Drop 3 AH", "Bootstrap")
    )
  )

p_smalln <- ggplot(plot_df, aes(x = scenario, y = brown_zsummary)) +
  geom_hline(yintercept = 2, linetype = "dashed", color = "#777777") +
  geom_hline(yintercept = 10, linetype = "dotted", color = "#999999") +
  geom_boxplot(outlier.shape = NA, fill = "#d9e6f2", color = "#2f4f6f", width = 0.65) +
  geom_jitter(width = 0.14, height = 0, size = 1.8, alpha = 0.75, color = "#b24c63") +
  labs(
    title = "Brown-module preservation remains moderate under ALD sample perturbation",
    subtitle = "Reference network fixed to MASLD; ALD test set perturbed with reduced sample scenarios",
    x = NULL,
    y = "Brown-module Z-summary"
  ) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 15, hjust = 1))

ggsave(
  filename = file.path(FIG_DIR, "ALD_smallN_brown_preservation_sensitivity.pdf"),
  plot = p_smalln,
  width = 8.8,
  height = 4.8
)

deg_plot_df <- deg_summary %>%
  select(fc_threshold, masld_deg_n, ald_deg_n, shared_deg_n, brown_genes_shared_n) %>%
  tidyr::pivot_longer(
    cols = -fc_threshold,
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = factor(
      metric,
      levels = c("masld_deg_n", "ald_deg_n", "shared_deg_n", "brown_genes_shared_n"),
      labels = c("MASLD DEGs", "ALD DEGs", "Shared DEGs", "Brown genes within shared DEGs")
    )
  )

p_deg <- ggplot(deg_plot_df, aes(x = factor(fc_threshold), y = value, fill = metric)) +
  geom_col(position = "dodge", width = 0.72) +
  scale_fill_manual(values = c("#3a6ea5", "#b85c38", "#5a9367", "#8c6bb1")) +
  labs(
    title = "DEG overlap contracts under a stricter fold-change threshold",
    x = "Absolute fold-change threshold",
    y = "Gene count",
    fill = NULL
  ) +
  theme_classic(base_size = 11)

ggsave(
  filename = file.path(FIG_DIR, "DEG_threshold_sensitivity_counts.pdf"),
  plot = p_deg,
  width = 8.2,
  height = 4.8
)

message("Writing compact text summary...")
summary_lines <- c(
  "Revision sensitivity analyses",
  sprintf("Generated on: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "1) DEG threshold sensitivity",
  paste(capture.output(print(deg_summary)), collapse = "\n"),
  "",
  "2) ALD small-sample preservation sensitivity",
  paste(capture.output(print(smalln_summary)), collapse = "\n")
)
writeLines(summary_lines, con = file.path(TAB_DIR, "revision_sensitivity_summary.txt"))

message("Revision sensitivity analyses complete.")
