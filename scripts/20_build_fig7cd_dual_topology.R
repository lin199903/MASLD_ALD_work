##############################################################
# MASLD-ALD Study
# Script 20: Build Figure 7C/7D dual topology panel
#
# Inputs:
# - GSE202379_communication_topology_compartment.csv
# - GSE236382_communication_topology_compartment.csv
#
# Output:
# - Fig7CD_Communication_Topology_MASLD_vs_AH.pdf
##############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
})

ROOT_DIR <- "."
PROJ_DIR <- "MASLD_ALD"
IN_DIR <- file.path(PROJ_DIR, "output", "data", "scst_results")
OUT_DIR <- file.path(PROJ_DIR, "output", "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

f202 <- file.path(IN_DIR, "GSE202379_communication_topology_compartment.csv")
f236 <- file.path(IN_DIR, "GSE236382_communication_topology_compartment.csv")

if (!file.exists(f202) || !file.exists(f236)) {
  stop("Missing topology files. Need both GSE202379 and GSE236382 topology outputs.")
}

d202 <- read_csv(f202, show_col_types = FALSE) %>%
  transmute(
    sender_compartment,
    receiver_compartment,
    total_score = as.numeric(total_score),
    dataset = "C  MASLD-side (GSE202379)"
  )

d236 <- read_csv(f236, show_col_types = FALSE) %>%
  transmute(
    sender_compartment,
    receiver_compartment,
    total_score = as.numeric(total_score),
    dataset = "D  AH-side (GSE236382)"
  )

d <- bind_rows(d202, d236)

# Harmonize ordering for readability
sender_order <- c(
  "Hepatocyte", "Endothelial/Portal", "Cholangiocyte",
  "Macrophage/Kupffer", "Neutrophil", "Lymphoid"
)
receiver_order <- c("Fibroblast/HSC", "Cholangiocyte", "Macrophage/Kupffer", "Lymphoid", "Neutrophil")

d <- d %>%
  mutate(
    sender_compartment = factor(sender_compartment, levels = sender_order),
    receiver_compartment = factor(receiver_compartment, levels = rev(receiver_order))
  )

p <- ggplot(d, aes(x = sender_compartment, y = receiver_compartment, fill = total_score)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_viridis_c(option = "C") +
  facet_wrap(~dataset, ncol = 2) +
  labs(
    title = "Figure 7C/7D: Communication topology toward fibrogenic receiving niches",
    x = "Sender compartment",
    y = "Receiver compartment",
    fill = "Total score"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid = element_blank()
  )

ggsave(file.path(OUT_DIR, "Fig7CD_Communication_Topology_MASLD_vs_AH.pdf"), p, width = 11.5, height = 4.8)

cat("Saved:", file.path(OUT_DIR, "Fig7CD_Communication_Topology_MASLD_vs_AH.pdf"), "\n")
cat("=== Script 20 complete ===\n")

