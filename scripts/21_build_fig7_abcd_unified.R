##############################################################
# MASLD-ALD Study
# Script 21: Build unified Figure 7 (A/B/C/D)
#
# A: Pseudobulk brown-module (fibrogenic compartments)
# B: Pseudobulk AH-immune score (immune compartments)
# C: MASLD-side communication topology (GSE202379)
# D: AH-side communication topology (GSE236382)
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

f_pb <- file.path(IN_DIR, "GSE202379_pseudobulk_module_scores.csv")
f_c202 <- file.path(IN_DIR, "GSE202379_communication_topology_compartment.csv")
f_c236 <- file.path(IN_DIR, "GSE236382_communication_topology_compartment.csv")

stopifnot(file.exists(f_pb), file.exists(f_c202), file.exists(f_c236))

theme_set(theme_bw(base_size = 10))

## colors
col_control <- "#BDBDBD"
col_disease <- "#2C7FB8"   # MASLD side
col_brown <- "#8C6D31"     # fibrosis accent
col_ah <- "#D95F0E"        # AH accent

format_p <- function(p) {
  if (!is.finite(p) || is.na(p)) return("NA")
  if (p < 2e-16) return("< 2e-16")
  if (p < 1e-3) return(format(p, scientific = TRUE, digits = 2))
  format(round(p, 3), nsmall = 3)
}

calc_facet_stats <- function(df, metric_col, facet_col, group_col = "disease_binary") {
  out <- lapply(unique(df[[facet_col]]), function(cs) {
    d <- df[df[[facet_col]] == cs, , drop = FALSE]
    d <- d[is.finite(d[[metric_col]]), , drop = FALSE]
    if (nrow(d) < 4 || length(unique(d[[group_col]])) < 2) {
      return(data.frame(cell_state = cs, p = NA_real_, stringsAsFactors = FALSE))
    }
    p <- tryCatch(wilcox.test(d[[metric_col]] ~ d[[group_col]])$p.value, error = function(e) NA_real_)
    data.frame(cell_state = cs, p = p, stringsAsFactors = FALSE)
  })
  out <- bind_rows(out)
  out$p_adj_bh <- p.adjust(out$p, method = "BH")
  out
}

pb <- read_csv(f_pb, show_col_types = FALSE) %>%
  mutate(
    disease_binary = factor(disease_binary, levels = c("Control", "Disease")),
    cell_state = as.character(cell_state)
  )

## Panel A: fibrogenic compartments
fibro_states <- c("Stellate", "Cholangiocytes")
pa_df <- pb %>%
  filter(cell_state %in% fibro_states) %>%
  mutate(cell_state = factor(cell_state, levels = fibro_states))

pa_stats <- calc_facet_stats(pa_df, metric_col = "brown_score", facet_col = "cell_state")
pa_ann <- pa_df %>%
  group_by(cell_state) %>%
  summarize(y = max(brown_score, na.rm = TRUE) * 1.08, .groups = "drop") %>%
  left_join(pa_stats, by = c("cell_state")) %>%
  mutate(label = paste0("BH-adjusted P = ", vapply(p_adj_bh, format_p, character(1))))

pA <- ggplot(pa_df, aes(x = disease_binary, y = brown_score, fill = disease_binary)) +
  geom_boxplot(width = 0.62, outlier.shape = NA, alpha = 0.65) +
  geom_jitter(width = 0.12, size = 0.8, alpha = 0.5) +
  scale_fill_manual(values = c(Control = col_control, Disease = col_brown)) +
  facet_wrap(~cell_state, scales = "free_y") +
  geom_text(
    data = pa_ann, aes(x = 1.5, y = y, label = label),
    inherit.aes = FALSE, size = 2.8
  ) +
  labs(
    title = "A  Fibrosis-module enrichment in fibrogenic pseudobulk compartments",
    x = NULL,
    y = "Brown-module pseudobulk score"
  ) +
  theme(legend.position = "none")

## Panel B: immune compartments
immune_states <- c("Macrophages", "Neutrophils", "Lymphocytes")
pb_df <- pb %>%
  filter(cell_state %in% immune_states) %>%
  mutate(cell_state = factor(cell_state, levels = immune_states))

pb_stats <- calc_facet_stats(pb_df, metric_col = "ah_immune_score", facet_col = "cell_state")
pb_ann <- pb_df %>%
  group_by(cell_state) %>%
  summarize(y = max(ah_immune_score, na.rm = TRUE) * 1.08, .groups = "drop") %>%
  left_join(pb_stats, by = c("cell_state")) %>%
  mutate(label = paste0("BH-adjusted P = ", vapply(p_adj_bh, format_p, character(1))))

pB <- ggplot(pb_df, aes(x = disease_binary, y = ah_immune_score, fill = disease_binary)) +
  geom_boxplot(width = 0.62, outlier.shape = NA, alpha = 0.65) +
  geom_jitter(width = 0.12, size = 0.8, alpha = 0.5) +
  scale_fill_manual(values = c(Control = col_control, Disease = col_ah)) +
  facet_wrap(~cell_state, scales = "free_y") +
  geom_text(
    data = pb_ann, aes(x = 1.5, y = y, label = label),
    inherit.aes = FALSE, size = 2.8
  ) +
  labs(
    title = "B  AH immune-programme enrichment in immune pseudobulk compartments",
    x = NULL,
    y = "AH-immune pseudobulk score"
  ) +
  theme(legend.position = "none")

## Panel C/D: communication topology
prep_comm <- function(f, dataset_label) {
  read_csv(f, show_col_types = FALSE) %>%
    mutate(
      total_score = as.numeric(total_score),
      log_score = log10(total_score + 1e-4),
      dataset = dataset_label
    )
}

c202 <- prep_comm(f_c202, "C  MASLD-side topology (GSE202379)")
c236 <- prep_comm(f_c236, "D  AH-side topology (GSE236382)")
cd <- bind_rows(c202, c236)

sender_levels <- c("Hepatocyte", "Endothelial/Portal", "Cholangiocyte", "Macrophage/Kupffer", "Neutrophil", "Lymphoid")
receiver_levels <- c("Fibroblast/HSC", "Cholangiocyte", "Macrophage/Kupffer", "Neutrophil", "Lymphoid")

cd <- cd %>%
  mutate(
    sender_compartment = factor(sender_compartment, levels = sender_levels),
    receiver_compartment = factor(receiver_compartment, levels = rev(receiver_levels))
  )

# top link annotations for each dataset
top_links <- cd %>%
  group_by(dataset) %>%
  arrange(desc(total_score), .by_group = TRUE) %>%
  slice_head(n = 2) %>%
  mutate(lbl = paste0(sender_compartment, "â†?, receiver_compartment, ": ", round(total_score, 2))) %>%
  summarize(lbl = paste(lbl, collapse = "\n"), .groups = "drop")

pCD <- ggplot(cd, aes(x = sender_compartment, y = receiver_compartment, fill = log_score)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradientn(
    colours = c("#F7FCF5", "#74C476", "#238B45"),
    name = "log10(score)"
  ) +
  facet_wrap(~dataset, ncol = 2) +
  labs(
    title = "C/D  Communication topology toward fibrogenic receiving niches",
    x = "Sender compartment",
    y = "Receiver compartment"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid = element_blank()
  )

# split C and D panels for explicit A/B/C/D layout
pC <- pCD + facet_wrap(~dataset, ncol = 1) +
  coord_cartesian(clip = "off")

# Build separate C and D manually for clean 2x2 layout
make_single_comm <- function(d, title_text) {
  ggplot(d, aes(x = sender_compartment, y = receiver_compartment, fill = log_score)) +
    geom_tile(color = "white", linewidth = 0.25) +
    scale_fill_gradientn(
      colours = c("#F7FCF5", "#74C476", "#238B45"),
      limits = range(cd$log_score, na.rm = TRUE),
      name = "log10(score)"
    ) +
    labs(
      title = title_text,
      x = "Sender compartment",
      y = "Receiver compartment"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      panel.grid = element_blank()
    )
}

pC2 <- make_single_comm(c202, "C  MASLD communication topology converges on fibrogenic receiving niches")
pD2 <- make_single_comm(c236, "D  AH communication topology shows more immune-weighted upstream wiring")

## combine 2x2
fig7 <- (pA | pB) / (pC2 | pD2) +
  plot_annotation(
    theme = theme()
  )

out_file <- file.path(OUT_DIR, "Fig7_ABCD_Unified.pdf")
ggsave(out_file, fig7, width = 14, height = 10)

# save panel-level stats table for audit
stat_out <- bind_rows(
  pa_stats %>% mutate(panel = "A", metric = "brown_score"),
  pb_stats %>% mutate(panel = "B", metric = "ah_immune_score")
) %>%
  select(panel, cell_state, metric, p, p_adj_bh)
write_csv(stat_out, file.path(IN_DIR, "Fig7_AB_pseudobulk_stats.csv"))

writeLines(
  c(
    "Figure 7 unified build audit:",
    "- Panels A/B: donor-level pseudobulk with BH-adjusted Wilcoxon labels by cell state.",
    "- Panels C/D: hypothesis-driven communication topology; non-causal contextual support.",
    "- Fill scales harmonized within communication panels using shared log10(score) limits."
  ),
  file.path(PROJ_DIR, "output", "tables", "Fig7_unified_build_audit.txt")
)

cat("Saved:", out_file, "\n")
cat("=== Script 21 complete ===\n")
