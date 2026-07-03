##############################################################
# MASLD–ALD Study
# Script 04: DEG Analysis �?MASLD (GSE135251) and ALD (GSE28619)
#            Using limma, reference = Control in each dataset
##############################################################


library(limma)
library(dplyr)
library(ggplot2)
library(ggrepel)

out_dir   <- "MASLD_ALD/output/data"
fig_dir   <- "MASLD_ALD/output/figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ════════════════════════════════════════════════════════════
# Helper: run limma DEG
# ════════════════════════════════════════════════════════════
run_limma <- function(expr, group_vec, ref_group = "Control",
                      label = "DEG", fc_thr = 1.2, fdr_thr = 0.05) {
  group_vec <- factor(group_vec, levels = c(ref_group,
                       setdiff(unique(group_vec), ref_group)))
  design <- model.matrix(~ group_vec)
  fit    <- lmFit(expr, design)
  fit    <- eBayes(fit)

  # Extract all comparisons vs Control
  coef_names <- colnames(design)[-1]  # drop intercept
  all_res <- lapply(coef_names, function(cname) {
    tt <- topTable(fit, coef = cname, number = Inf, sort.by = "P")
    tt$gene     <- rownames(tt)
    tt$contrast <- gsub("group_vec", "", cname)
    tt$sig      <- tt$adj.P.Val < fdr_thr & abs(tt$logFC) >= log2(fc_thr)
    tt
  })
  res <- bind_rows(all_res)

  # Overall binary DEG: significant in ANY comparison vs control
  overall_sig <- res %>%
    filter(sig) %>%
    pull(gene) %>%
    unique()

  cat(label, "- Total DEGs (any group vs Control):", length(overall_sig), "\n")
  for (cname in coef_names) {
    sub <- res %>% filter(contrast == gsub("group_vec", "", cname), sig)
    cat("  ", gsub("group_vec","",cname), ": up =",
        sum(sub$logFC > 0), ", down =", sum(sub$logFC < 0), "\n")
  }

  list(full = res, sig_genes = overall_sig, fit = fit,
       design = design, label = label)
}

# ════════════════════════════════════════════════════════════
# 1. MASLD DEG �?GSE135251
# ════════════════════════════════════════════════════════════
cat("══ MASLD DEG (GSE135251) ══\n")
masld_obj <- readRDS(file.path(out_dir, "GSE135251_MASLD_prepared.rds"))
expr_masld  <- as.matrix(masld_obj$expr)
pd_masld    <- masld_obj$pdata

# Ensure log2 scale
if (max(expr_masld, na.rm = TRUE) > 50) {
  expr_masld <- log2(expr_masld + 1)
}

# Fix binary group (case-insensitive match for Control)
pd_masld <- pd_masld %>%
  mutate(masld_binary = ifelse(tolower(analysis_group) == "control", "Control", "MASLD"))

# Use binary group (MASLD vs Control) for primary DEG
deg_masld <- run_limma(
  expr   = expr_masld,
  group_vec = pd_masld$masld_binary,
  ref_group = "Control",
  label  = "MASLD",
  fc_thr = 1.2,
  fdr_thr = 0.05
)

# Also run fibrosis-stage DEG
deg_masld_stage <- run_limma(
  expr      = expr_masld,
  group_vec = pd_masld$analysis_group,
  ref_group = "control",
  label     = "MASLD_stages",
  fc_thr    = 1.2,
  fdr_thr   = 0.05
)

# ════════════════════════════════════════════════════════════
# 2. ALD DEG �?GSE28619 (primary)
# ════════════════════════════════════════════════════════════
cat("\n══ ALD DEG (GSE28619) ══\n")
if (!file.exists(file.path(out_dir, "GSE28619_processed.rds"))) {
  stop("GSE28619_processed.rds not found. Run script 03 first.")
}
ald_obj  <- readRDS(file.path(out_dir, "GSE28619_processed.rds"))
expr_ald <- as.matrix(ald_obj$expr)
pd_ald   <- ald_obj$pdata

deg_ald <- run_limma(
  expr      = expr_ald,
  group_vec = pd_ald$group,
  ref_group = "Control",
  label     = "ALD",
  fc_thr    = 1.2,
  fdr_thr   = 0.05
)

# ════════════════════════════════════════════════════════════
# 3. Intersection �?shared DEGs
# ════════════════════════════════════════════════════════════
cat("\n══ Shared DEGs ══\n")
shared_degs <- intersect(deg_masld$sig_genes, deg_ald$sig_genes)
masld_only  <- setdiff(deg_masld$sig_genes, deg_ald$sig_genes)
ald_only    <- setdiff(deg_ald$sig_genes, deg_masld$sig_genes)

cat("MASLD DEGs:", length(deg_masld$sig_genes), "\n")
cat("ALD DEGs:  ", length(deg_ald$sig_genes), "\n")
cat("Shared:    ", length(shared_degs), "\n")
cat("MASLD-only:", length(masld_only), "\n")
cat("ALD-only:  ", length(ald_only), "\n")

# Direction consistency for shared DEGs
shared_fc <- deg_masld$full %>%
  filter(gene %in% shared_degs, contrast == "MASLD") %>%
  select(gene, logFC_MASLD = logFC) %>%
  inner_join(
    deg_ald$full %>%
      filter(gene %in% shared_degs, contrast == "ALD_AH") %>%
      select(gene, logFC_ALD = logFC),
    by = "gene"
  ) %>%
  mutate(
    direction_consistent = sign(logFC_MASLD) == sign(logFC_ALD),
    direction = case_when(
      logFC_MASLD > 0 & logFC_ALD > 0 ~ "Both_Up",
      logFC_MASLD < 0 & logFC_ALD < 0 ~ "Both_Down",
      TRUE ~ "Discordant"
    )
  )

cat("\nShared DEG direction:\n")
print(table(shared_fc$direction))
cat("Direction consistent:", sum(shared_fc$direction_consistent),
    "/", nrow(shared_fc), "\n")

# ════════════════════════════════════════════════════════════
# 4. Volcano plot �?MASLD and ALD side by side
# ════════════════════════════════════════════════════════════
plot_volcano <- function(deg_full, contrast_name, title,
                         top_n = 20, fc_thr = log2(1.2)) {
  df <- deg_full %>%
    filter(contrast == contrast_name) %>%
    mutate(
      sig_label = case_when(
        adj.P.Val < 0.05 & logFC >  fc_thr ~ "Up",
        adj.P.Val < 0.05 & logFC < -fc_thr ~ "Down",
        TRUE ~ "NS"
      )
    )
  top_genes <- df %>%
    filter(sig_label != "NS") %>%
    arrange(adj.P.Val) %>%
    slice(1:top_n) %>%
    pull(gene)

  ggplot(df, aes(x = logFC, y = -log10(adj.P.Val), color = sig_label)) +
    geom_point(size = 0.6, alpha = 0.5) +
    geom_label_repel(
      data = df %>% filter(gene %in% top_genes),
      aes(label = gene), size = 2.5, max.overlaps = 30, show.legend = FALSE
    ) +
    scale_color_manual(values = c(Up = "#CC3333", Down = "#3366CC", NS = "grey70")) +
    geom_vline(xintercept = c(-fc_thr, fc_thr), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    labs(title = title, x = "log2 Fold Change", y = "-log10 FDR", color = NULL) +
    theme_classic(base_size = 11)
}

p_masld <- plot_volcano(deg_masld$full, "MASLD", "MASLD vs Control (GSE135251)")
p_ald   <- plot_volcano(deg_ald$full,   "ALD_AH", "AH vs Control (GSE28619)")

ggsave(file.path(fig_dir, "volcano_MASLD.pdf"), p_masld, width=7, height=5)
ggsave(file.path(fig_dir, "volcano_ALD.pdf"),   p_ald,   width=7, height=5)

# ════════════════════════════════════════════════════════════
# 5. Save outputs
# ════════════════════════════════════════════════════════════
deg_summary <- data.frame(
  category     = c("MASLD_DEGs", "ALD_DEGs", "Shared", "MASLD_only", "ALD_only"),
  n_genes      = c(length(deg_masld$sig_genes), length(deg_ald$sig_genes),
                   length(shared_degs), length(masld_only), length(ald_only))
)
write.csv(deg_summary, file.path(out_dir, "DEG_summary.csv"), row.names = FALSE)

write.csv(data.frame(gene = shared_degs),
          file.path(out_dir, "shared_DEGs.csv"), row.names = FALSE)
write.csv(data.frame(gene = masld_only),
          file.path(out_dir, "MASLD_only_DEGs.csv"), row.names = FALSE)
write.csv(data.frame(gene = ald_only),
          file.path(out_dir, "ALD_only_DEGs.csv"), row.names = FALSE)
write.csv(shared_fc,
          file.path(out_dir, "shared_DEGs_direction.csv"), row.names = FALSE)

saveRDS(list(
  masld = deg_masld,
  masld_stage = deg_masld_stage,
  ald   = deg_ald,
  shared = shared_degs,
  masld_only = masld_only,
  ald_only = ald_only,
  shared_fc = shared_fc
), file.path(out_dir, "DEG_results.rds"))

cat("\n�?Script 04 complete.\n")
