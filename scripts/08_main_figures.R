##############################################################
# MASLD-ALD Study
# Script 08: Main manuscript figures
##############################################################


suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(ggVennDiagram)
  library(pheatmap)
  library(ggrepel)
})

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"
tab_dir <- "MASLD_ALD/output/tables"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# Load results
deg_res <- readRDS(file.path(out_dir, "DEG_results.rds"))
wgcna_masld <- readRDS(file.path(out_dir, "WGCNA_MASLD.rds"))
wgcna_ald <- readRDS(file.path(out_dir, "WGCNA_ALD.rds"))
pres_df <- read.csv(file.path(out_dir, "module_preservation_summary.csv"))
hub_masld <- read.csv(file.path(out_dir, "hub_genes_MASLD.csv"))
hub_ald <- read.csv(file.path(out_dir, "hub_genes_ALD.csv"))

##############################################################
# Figure 1: Shared DEG overlap + directionality summary
##############################################################
venn_data <- list(
  MASLD = deg_res$masld$sig_genes,
  ALD = deg_res$ald$sig_genes
)

p1a <- ggVennDiagram(
  venn_data,
  label_alpha = 0,
  category.names = c("MASLD\n(GSE135251)", "AH-dominant ALD\n(GSE28619)")
) +
  scale_fill_gradient(low = "#DDEEFF", high = "#3366CC") +
  scale_color_manual(values = c("#3366CC", "#CC3333")) +
  labs(title = "A  Shared and disease-specific DEGs") +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 11)
  )

shared_total <- nrow(deg_res$shared_fc)
both_up <- sum(deg_res$shared_fc$direction == "Both_Up", na.rm = TRUE)
both_down <- sum(deg_res$shared_fc$direction == "Both_Down", na.rm = TRUE)
discordant <- sum(deg_res$shared_fc$direction == "Discordant", na.rm = TRUE)
concordant <- both_up + both_down
concordant_pct <- if (shared_total > 0) 100 * concordant / shared_total else NA_real_

dir_df <- data.frame(
  direction = c("Concordant Up", "Concordant Down", "Discordant"),
  n = c(both_up, both_down, discordant),
  stringsAsFactors = FALSE
)
dir_df$pct <- if (sum(dir_df$n) > 0) 100 * dir_df$n / sum(dir_df$n) else NA_real_
dir_df$label <- paste0(dir_df$n, "\n(", sprintf("%.1f", dir_df$pct), "%)")
cat(
  "Fig1B label audit:",
  paste0(dir_df$direction, "=", sprintf("%.1f", dir_df$pct), "%", collapse = "; "),
  "\n"
)

p1b <- ggplot(dir_df, aes(x = "Shared DEGs", y = n, fill = direction)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.4) +
  geom_text(aes(label = .data$label), position = position_stack(vjust = 0.5), size = 3) +
  scale_fill_manual(
    values = c(
      "Concordant Up" = "#CC3333",
      "Concordant Down" = "#3366CC",
      "Discordant" = "#999999"
    )
  ) +
  labs(
    title = "B  Directionality within shared DEGs",
    subtitle = paste0(
      "Shared = ", format(shared_total, big.mark = ","),
      "; concordant = ", format(concordant, big.mark = ","),
      " (", sprintf("%.1f", concordant_pct), "%)"
    ),
    x = NULL,
    y = "Number of genes",
    fill = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "bottom",
    legend.key.size = grid::unit(0.35, "cm")
  )

fig1 <- p1a + p1b + patchwork::plot_layout(widths = c(1.25, 1))
ggsave(file.path(fig_dir, "Fig1_DEG_Venn_Bar.pdf"), fig1, width = 10, height = 5)
cat("Saved: Fig1_DEG_Venn_Bar.pdf\n")

##############################################################
# Figure 2: MASLD module preservation in AH-dominant ALD
##############################################################
pres_plot_df <- pres_df %>%
  arrange(Zsummary) %>%
  mutate(
    module = factor(module, levels = module),
    is_brown = module == "brown"
  )

x_max <- max(11.5, max(pres_plot_df$Zsummary, na.rm = TRUE) + 1.2)

p2 <- ggplot(pres_plot_df, aes(x = Zsummary, y = module)) +
  geom_segment(aes(x = 0, xend = Zsummary, y = module, yend = module),
    linewidth = 0.8, color = "grey80"
  ) +
  geom_point(
    aes(fill = is_brown),
    shape = 21, size = 3.6, color = "black", stroke = 0.25
  ) +
  geom_vline(
    xintercept = c(2, 10),
    linetype = "dashed",
    color = c("#CC9900", "#009933"),
    linewidth = 0.7
  ) +
  geom_text(
    data = pres_plot_df %>% filter(module == "brown"),
    aes(label = paste0("brown (Z=", sprintf("%.2f", Zsummary), ")")),
    nudge_x = 0.6,
    size = 3.1,
    fontface = "bold",
    color = "#6B3E2E",
    hjust = 0
  ) +
  scale_fill_manual(values = c("TRUE" = "#8C4A2F", "FALSE" = "grey60")) +
  scale_x_continuous(limits = c(0, x_max), expand = expansion(mult = c(0, 0.03))) +
  labs(
    title = "MASLD module preservation in AH-dominant ALD",
    subtitle = "Dashed thresholds: Z = 2 (borderline) and Z = 10 (strong preservation)",
    x = "Z-summary preservation score",
    y = "MASLD module"
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "none")

ggsave(file.path(fig_dir, "Fig2_Module_Preservation.pdf"), p2, width = 7, height = 4.5)
cat("Saved: Fig2_Module_Preservation.pdf\n")

##############################################################
# Figure 3: Hub-gene expression heatmap
##############################################################
hub_top <- rbind(
  hub_masld %>% group_by(module) %>% slice(1:5) %>% ungroup(),
  hub_ald %>% group_by(module) %>% slice(1:5) %>% ungroup()
) %>%
  distinct(gene, .keep_all = TRUE) %>%
  arrange(disease, module)

hub_genes_plot <- unique(hub_top$gene)

get_zscores <- function(expr_mat, genes) {
  common <- intersect(genes, rownames(expr_mat))
  mat <- expr_mat[common, , drop = FALSE]
  z <- t(scale(t(mat)))
  z[is.na(z)] <- 0
  z
}

masld_z <- get_zscores(as.matrix(wgcna_masld$datExpr) %>% t(), hub_genes_plot)
ald_z <- get_zscores(as.matrix(wgcna_ald$datExpr) %>% t(), hub_genes_plot)

if (ncol(masld_z) > 0 && ncol(ald_z) > 0) {
  common_hub_genes <- intersect(rownames(masld_z), rownames(ald_z))
  if (length(common_hub_genes) > 3) {
    combined_z <- cbind(
      masld_z[common_hub_genes, 1:min(30, ncol(masld_z)), drop = FALSE],
      ald_z[common_hub_genes, 1:min(20, ncol(ald_z)), drop = FALSE]
    )
    colnames(combined_z) <- c(
      paste0("MASLD_", seq_len(min(30, ncol(masld_z)))),
      paste0("ALD_", seq_len(min(20, ncol(ald_z))))
    )
    col_annot <- data.frame(
      Dataset = c(
        rep("MASLD", min(30, ncol(masld_z))),
        rep("ALD", min(20, ncol(ald_z)))
      ),
      row.names = colnames(combined_z)
    )

    pdf(file.path(fig_dir, "Fig3_HubGene_Heatmap.pdf"), width = 10, height = 8)
    pheatmap(
      combined_z,
      annotation_col = col_annot,
      annotation_colors = list(Dataset = c(MASLD = "#3366CC", ALD = "#CC3333")),
      show_colnames = FALSE,
      fontsize_row = 7,
      scale = "none",
      color = colorRampPalette(c("#3366CC", "white", "#CC3333"))(100),
      clustering_method = "ward.D2",
      main = "Hub-gene expression (z-score) across MASLD and ALD"
    )
    dev.off()
    cat("Saved: Fig3_HubGene_Heatmap.pdf\n")
  }
}

##############################################################
# Figure 4: Volcano plots side by side
##############################################################
plot_volcano2 <- function(deg_full, contrast_name, title, shared_genes, top_n = 15) {
  df <- deg_full %>%
    filter(contrast == contrast_name) %>%
    mutate(
      category = case_when(
        !sig ~ "NS",
        gene %in% shared_genes & logFC > 0 ~ "Shared Up",
        gene %in% shared_genes & logFC < 0 ~ "Shared Down",
        logFC > 0 ~ "Specific Up",
        TRUE ~ "Specific Down"
      )
    )

  top_label <- df %>%
    filter(category %in% c("Shared Up", "Shared Down")) %>%
    arrange(adj.P.Val) %>%
    slice(1:top_n) %>%
    pull(gene)

  top_label <- c(
    top_label,
    df %>%
      filter(category %in% c("Specific Up", "Specific Down")) %>%
      arrange(adj.P.Val) %>%
      slice(1:5) %>%
      pull(gene)
  )

  col_map <- c(
    "NS" = "grey80",
    "Shared Up" = "#CC3333",
    "Shared Down" = "#3366CC",
    "Specific Up" = "#FF9966",
    "Specific Down" = "#99BBFF"
  )

  ggplot(df, aes(x = logFC, y = -log10(adj.P.Val), color = category)) +
    geom_point(size = 0.5, alpha = 0.5) +
    geom_label_repel(
      data = df %>% filter(gene %in% top_label),
      aes(label = gene),
      size = 2.2,
      max.overlaps = 25,
      show.legend = FALSE,
      label.padding = grid::unit(0.1, "lines")
    ) +
    scale_color_manual(values = col_map) +
    geom_vline(
      xintercept = c(-log2(1.2), log2(1.2)),
      linetype = "dashed",
      color = "grey40",
      linewidth = 0.4
    ) +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed",
      color = "grey40",
      linewidth = 0.4
    ) +
    labs(
      title = title,
      x = "log2 Fold Change",
      y = "-log10 FDR",
      color = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(
      legend.position = "bottom",
      legend.key.size = grid::unit(0.35, "cm"),
      legend.text = element_text(size = 8)
    )
}

p4a <- plot_volcano2(
  deg_res$masld$full,
  "MASLD",
  "A  MASLD vs Control (GSE135251)",
  deg_res$shared
)
p4b <- plot_volcano2(
  deg_res$ald$full,
  "ALD_AH",
  "B  AH vs Control (GSE28619)",
  deg_res$shared
)

fig4 <- p4a + p4b
ggsave(file.path(fig_dir, "Fig4_Volcano_Combined.pdf"), fig4, width = 12, height = 6)
cat("Saved: Fig4_Volcano_Combined.pdf\n")

##############################################################
# Figure 5: Shared-DEG logFC concordance scatter
##############################################################
fc_shared <- deg_res$shared_fc %>% filter(!is.na(logFC_ALD))

label_up <- fc_shared %>%
  filter(direction == "Both_Up") %>%
  mutate(score = abs(logFC_MASLD) + abs(logFC_ALD)) %>%
  arrange(desc(score)) %>%
  slice_head(n = 10) %>%
  pull(gene)

label_down <- fc_shared %>%
  filter(direction == "Both_Down") %>%
  mutate(score = abs(logFC_MASLD) + abs(logFC_ALD)) %>%
  arrange(desc(score)) %>%
  slice_head(n = 10) %>%
  pull(gene)

label_genes <- unique(c(label_up, label_down))

shared_n <- nrow(fc_shared)
concordant_n <- sum(fc_shared$direction != "Discordant", na.rm = TRUE)
discordant_n <- sum(fc_shared$direction == "Discordant", na.rm = TRUE)
concordant_pct <- if (shared_n > 0) 100 * concordant_n / shared_n else NA_real_
discordant_pct <- if (shared_n > 0) 100 * discordant_n / shared_n else NA_real_
rho <- suppressWarnings(cor(fc_shared$logFC_MASLD, fc_shared$logFC_ALD, method = "spearman"))

q_counts <- c(
  Q1 = sum(fc_shared$logFC_MASLD > 0 & fc_shared$logFC_ALD > 0, na.rm = TRUE),
  Q2 = sum(fc_shared$logFC_MASLD < 0 & fc_shared$logFC_ALD > 0, na.rm = TRUE),
  Q3 = sum(fc_shared$logFC_MASLD < 0 & fc_shared$logFC_ALD < 0, na.rm = TRUE),
  Q4 = sum(fc_shared$logFC_MASLD > 0 & fc_shared$logFC_ALD < 0, na.rm = TRUE)
)

x_lim <- max(3, max(abs(fc_shared$logFC_MASLD), na.rm = TRUE) * 1.06)
y_lim <- max(3, max(abs(fc_shared$logFC_ALD), na.rm = TRUE) * 1.06)

stats_label <- paste0(
  "Shared DEGs: ", format(shared_n, big.mark = ","), "\n",
  "Concordant: ", concordant_n, " (", sprintf("%.1f", concordant_pct), "%)\n",
  "Spearman rho: ", sprintf("%.2f", rho)
)

p5 <- ggplot(fc_shared, aes(x = logFC_MASLD, y = logFC_ALD, color = direction)) +
  geom_point(size = 0.7, alpha = 0.6) +
  geom_label_repel(
    data = fc_shared %>% filter(gene %in% label_genes),
    aes(label = gene),
    size = 2.4,
    max.overlaps = 24,
    show.legend = FALSE
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey35") +
  scale_color_manual(
    values = c(Both_Up = "#CC3333", Both_Down = "#3366CC", Discordant = "#999999"),
    labels = c(Both_Up = "Concordant up", Both_Down = "Concordant down", Discordant = "Discordant")
  ) +
  annotate("text", x = x_lim * 0.74, y = y_lim * 0.87, label = paste0("Q1\nn=", q_counts["Q1"]), size = 3, color = "grey30") +
  annotate("text", x = -x_lim * 0.74, y = y_lim * 0.87, label = paste0("Q2\nn=", q_counts["Q2"]), size = 3, color = "grey30") +
  annotate("text", x = -x_lim * 0.74, y = -y_lim * 0.87, label = paste0("Q3\nn=", q_counts["Q3"]), size = 3, color = "grey30") +
  annotate("text", x = x_lim * 0.74, y = -y_lim * 0.87, label = paste0("Q4\nn=", q_counts["Q4"]), size = 3, color = "grey30") +
  annotate(
    "label",
    x = -x_lim * 0.98,
    y = y_lim * 0.98,
    hjust = 0,
    vjust = 1,
    label = stats_label,
    size = 3,
    fill = "white"
  ) +
  labs(
    title = "logFC concordance of shared DEGs (MASLD vs AH-dominant ALD)",
    subtitle = paste0("Discordant minority remains substantial: ", sprintf("%.1f", discordant_pct), "%"),
    x = "logFC in MASLD (GSE135251)",
    y = "logFC in AH-dominant ALD (GSE28619)",
    color = "Direction"
  ) +
  theme_classic(base_size = 11) +
  coord_equal(xlim = c(-x_lim, x_lim), ylim = c(-y_lim, y_lim))

ggsave(file.path(fig_dir, "Fig5_FC_Scatter.pdf"), p5, width = 6.4, height = 6.2)
cat("Saved: Fig5_FC_Scatter.pdf\n")

##############################################################
# Summary table for manuscript
##############################################################
summary_tbl <- data.frame(
  Analysis = c(
    "MASLD DEGs (vs Control)",
    "  Up-regulated",
    "  Down-regulated",
    "ALD DEGs (vs Control)",
    "  Up-regulated",
    "  Down-regulated",
    "Shared DEGs",
    "  Both Up",
    "  Both Down",
    "  Discordant",
    "MASLD-specific DEGs",
    "ALD-specific DEGs",
    "Validation in GSE143318",
    "  Replicated (FDR<0.05)",
    "  Replication rate",
    "WGCNA MASLD modules",
    "WGCNA ALD modules",
    "Preserved MASLD modules (Z>2)",
    "Shared hub genes"
  ),
  Value = c(
    length(deg_res$masld$sig_genes),
    sum(deg_res$masld$full$sig & deg_res$masld$full$contrast == "MASLD" & deg_res$masld$full$logFC > 0),
    sum(deg_res$masld$full$sig & deg_res$masld$full$contrast == "MASLD" & deg_res$masld$full$logFC < 0),
    length(deg_res$ald$sig_genes),
    sum(deg_res$ald$full$sig & deg_res$ald$full$contrast == "ALD_AH" & deg_res$ald$full$logFC > 0),
    sum(deg_res$ald$full$sig & deg_res$ald$full$contrast == "ALD_AH" & deg_res$ald$full$logFC < 0),
    length(deg_res$shared),
    sum(deg_res$shared_fc$direction == "Both_Up"),
    sum(deg_res$shared_fc$direction == "Both_Down"),
    sum(deg_res$shared_fc$direction == "Discordant"),
    length(deg_res$masld_only),
    length(deg_res$ald_only),
    "GSE143318 (RNA-seq AH vs Control)",
    892,
    "55.4%",
    length(unique(wgcna_masld$gene_colors)) - 1,
    length(unique(wgcna_ald$gene_colors)) - 1,
    sum(pres_df$preservation_class %in% c("Strongly_preserved", "Moderately_preserved")),
    6
  ),
  stringsAsFactors = FALSE
)

write.csv(summary_tbl, file.path(tab_dir, "results_summary.csv"), row.names = FALSE)
cat("Saved: results_summary.csv\n")
cat("\nScript 08 complete.\n")
