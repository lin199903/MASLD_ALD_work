##############################################################
# MASLD-ALD Study
# Script 18: Build Figure 6 panel set from GSE202379 summaries
#
# Panels:
# - 6A brown-module score by cell state
# - 6B fibrosis hub genes (AQP1/LTBP2/EFEMP1)
# - 6C AH-immune score by cell state
# - 6D immune hubs (TYROBP/MRC1/IL10RA/IL6R)
##############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(patchwork)
})

ROOT_DIR <- "."
PROJ_DIR <- "MASLD_ALD"
IN_DIR <- file.path(PROJ_DIR, "output", "data", "scst_results")
OUT_DIR <- file.path(PROJ_DIR, "output", "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

f_scores <- file.path(IN_DIR, "GSE202379_cell_state_module_scores.csv")
f_hubs <- file.path(IN_DIR, "GSE202379_hub_expression_by_cell_state.csv")

if (!file.exists(f_scores) || !file.exists(f_hubs)) {
  stop("Missing required scRNA summary files in ", IN_DIR)
}

scores <- read_csv(f_scores, show_col_types = FALSE)
hubs <- read_csv(f_hubs, show_col_types = FALSE)

scores <- scores %>%
  mutate(cell_state = as.character(cell_state))

score_order <- scores %>%
  arrange(desc(brown_mean)) %>%
  pull(cell_state)

scores <- scores %>%
  mutate(cell_state = factor(cell_state, levels = rev(score_order)))

## Panel 6A: brown score by cell state
p6a <- ggplot(scores, aes(x = brown_mean, y = cell_state, fill = brown_mean)) +
  geom_col(width = 0.75) +
  scale_fill_viridis_c(option = "C") +
  labs(
    title = "A  Conserved brown-module score across cell states",
    x = "Mean brown-module score",
    y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "none")

ggsave(
  file.path(OUT_DIR, "Fig6A_BrownScore_CellStates_GSE202379.pdf"),
  p6a, width = 6.4, height = 4.8
)

## Panel 6C: AH-immune score by cell state
scores_c <- scores %>%
  mutate(cell_state = factor(as.character(cell_state), levels = rev(scores %>% arrange(desc(ah_immune_mean)) %>% pull(cell_state))))

p6c <- ggplot(scores_c, aes(x = ah_immune_mean, y = cell_state, fill = ah_immune_mean)) +
  geom_col(width = 0.75) +
  scale_fill_viridis_c(option = "B") +
  labs(
    title = "C  AH-weighted immune-programme score across cell states",
    x = "Mean AH-immune score",
    y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "none")

ggsave(
  file.path(OUT_DIR, "Fig6C_AHImmuneScore_CellStates_GSE202379.pdf"),
  p6c, width = 6.4, height = 4.8
)

## Long format for hub heatmaps
hubs <- hubs %>% mutate(cell_state = as.character(cell_state))

as_z <- function(x) {
  if (all(is.na(x))) return(x)
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

mk_hub_panel <- function(genes, panel_title, out_file) {
  present <- intersect(genes, colnames(hubs))
  if (length(present) == 0) return(NULL)

  d <- hubs %>%
    select(cell_state, all_of(present)) %>%
    pivot_longer(cols = all_of(present), names_to = "gene", values_to = "expr") %>%
    group_by(gene) %>%
    mutate(expr_z = as_z(expr)) %>%
    ungroup()

  # order cell states by mean z of selected genes
  cs_order <- d %>%
    group_by(cell_state) %>%
    summarize(m = mean(expr_z, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(m)) %>%
    pull(cell_state)

  d <- d %>%
    mutate(
      cell_state = factor(cell_state, levels = rev(cs_order)),
      gene = factor(gene, levels = present)
    )

  p <- ggplot(d, aes(x = gene, y = cell_state, fill = expr_z)) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
    labs(
      title = panel_title,
      x = NULL,
      y = NULL,
      fill = "Z-score"
    ) +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      panel.grid = element_blank()
    )

  ggsave(file.path(OUT_DIR, out_file), p, width = 6.4, height = 4.8)
  p
}

## Panel 6B
p6b <- mk_hub_panel(
  genes = c("AQP1", "LTBP2", "EFEMP1"),
  panel_title = "B  Fibrosis hub genes in cell states",
  out_file = "Fig6B_FibrosisHub_Heatmap_GSE202379.pdf"
)

## Panel 6D
p6d <- mk_hub_panel(
  genes = c("TYROBP", "MRC1", "IL10RA", "IL6R"),
  panel_title = "D  Differential immune-hub state restriction",
  out_file = "Fig6D_ImmuneHub_Heatmap_GSE202379.pdf"
)

## Combined panel for main-text Figure 3: relabel to C-F to follow the
## preceding two-panel cell-deconvolution figure (A-B).
if (!is.null(p6b) && !is.null(p6d)) {
  p6a_main <- p6a + labs(title = "C  Conserved brown-module score across cell states")
  p6b_main <- p6b + labs(title = "D  Fibrosis hub genes in cell states")
  p6c_main <- p6c + labs(title = "E  AH-weighted immune-programme score across cell states")
  p6d_main <- p6d + labs(title = "F  Differential immune-hub state restriction")

  fig6_main <- (p6a_main | p6b_main) / (p6c_main | p6d_main) +
    patchwork::plot_annotation(
      theme = theme(plot.background = element_rect(fill = "white", color = NA))
    )

  ggsave(
    file.path(OUT_DIR, "Fig6_scRNA_Anchoring_GSE202379.pdf"),
    fig6_main, width = 13, height = 9.6
  )
}

cat("Saved Figure 6 panel set in:", OUT_DIR, "\n")
cat("=== Script 18 complete ===\n")
