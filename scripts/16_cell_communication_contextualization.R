##############################################################
# MASLD-ALD Study
# Script 16: Hypothesis-driven communication contextualization
#
# Target manuscript section:
# - 3.8 Cell-cell communication suggests convergent niches
#
# Notes:
# - This script is hypothesis-driven and non-causal.
# - Outputs are contextual topology support, not definitive mechanism.
##############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
})

ROOT_DIR <- "."
PROJ_DIR <- "MASLD_ALD"
CORE_DIR <- file.path(PROJ_DIR, "output", "data", "scst_core")
DATA202 <- file.path(CORE_DIR, "GSE202379")
DATA236 <- file.path(CORE_DIR, "GSE236382")
OUT_DATA_DIR <- file.path(PROJ_DIR, "output", "data", "scst_results")
OUT_FIG_DIR <- file.path(PROJ_DIR, "output", "figures")
OUT_TABLE_DIR <- file.path(PROJ_DIR, "output", "tables")

dir.create(OUT_DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== Script 16: Communication contextualization ===\n")

gunzip_once <- function(src_gz, dest_file) {
  if (file.exists(dest_file) && file.info(dest_file)$size > 0) return(invisible(dest_file))
  in_con <- gzfile(src_gz, open = "rb")
  out_con <- file(dest_file, open = "wb")
  on.exit({
    try(close(in_con), silent = TRUE)
    try(close(out_con), silent = TRUE)
  }, add = TRUE)
  repeat {
    buf <- readBin(in_con, what = "raw", n = 1024 * 1024)
    if (length(buf) == 0) break
    writeBin(buf, out_con)
  }
  invisible(dest_file)
}

find_meta_col <- function(md, patterns, min_unique = 2, max_unique = 300) {
  nms <- names(md)
  lnms <- tolower(nms)
  for (pat in patterns) {
    idx <- grep(pat, lnms)
    if (length(idx) == 0) next
    for (i in idx) {
      u <- length(unique(md[[nms[i]]]))
      if (u >= min_unique && u <= max_unique) return(nms[i])
    }
  }
  NA_character_
}

map_compartment <- function(x) {
  lx <- tolower(x)
  if (grepl("macro|kupffer|monocyte", lx)) return("Macrophage/Kupffer")
  if (grepl("stellate|hsc|fibro|mesench|myofib", lx)) return("Fibroblast/HSC")
  if (grepl("cholang|duct", lx)) return("Cholangiocyte")
  if (grepl("endo|lsec|vascular|portal", lx)) return("Endothelial/Portal")
  if (grepl("hepat", lx)) return("Hepatocyte")
  "Other"
}

lr_pairs <- tibble::tribble(
  ~ligand, ~receptor, ~axis,
  "TGFB1", "TGFBR1", "TGFb",
  "TGFB1", "TGFBR2", "TGFb",
  "PDGFB", "PDGFRB", "PDGF",
  "TNF", "TNFRSF1A", "TNF",
  "IL1B", "IL1R1", "IL1",
  "CXCL12", "CXCR4", "Chemokine",
  "CCL2", "CCR2", "Chemokine",
  "OSM", "OSMR", "OSM",
  "JAG1", "NOTCH3", "Notch"
)

seu_gz <- file.path(DATA202, "GSE202379_SeuratObject_AllCells.rds.gz")
seu_rds <- sub("\\.gz$", "", seu_gz)
if (!file.exists(seu_gz)) stop("Missing GSE202379 Seurat object: ", seu_gz)
gunzip_once(seu_gz, seu_rds)

cat("Loading GSE202379 Seurat object...\n")
seu <- readRDS(seu_rds)
if ("RNA" %in% Assays(seu)) DefaultAssay(seu) <- "RNA"
mat <- GetAssayData(seu, assay = DefaultAssay(seu), layer = "data")

md <- seu@meta.data
cell_col <- find_meta_col(md, c("cell.annotation", "celltype", "cell_type", "annotation", "cluster", "seurat_clusters"))
if (is.na(cell_col)) cell_col <- "seurat_clusters"
md$cell_state <- as.character(md[[cell_col]])
md$compartment <- vapply(md$cell_state, map_compartment, character(1))

cell_states <- sort(unique(md$cell_state))
state_comp <- distinct(md, cell_state, compartment)

genes_needed <- unique(c(lr_pairs$ligand, lr_pairs$receptor))
genes_present <- intersect(genes_needed, rownames(mat))

expr_state <- lapply(cell_states, function(cs) {
  idx <- which(md$cell_state == cs)
  if (length(idx) == 0) return(NULL)
  vals <- Matrix::rowMeans(mat[genes_present, idx, drop = FALSE])
  data.frame(cell_state = cs, gene = names(vals), expr = as.numeric(vals), stringsAsFactors = FALSE)
})
expr_state <- bind_rows(expr_state)
expr_state <- left_join(expr_state, state_comp, by = "cell_state")

senders <- state_comp %>%
  filter(compartment %in% c("Macrophage/Kupffer", "Cholangiocyte", "Endothelial/Portal", "Hepatocyte"))
receivers <- state_comp %>%
  filter(compartment %in% c("Fibroblast/HSC", "Cholangiocyte"))

if (nrow(senders) == 0 || nrow(receivers) == 0) {
  stop("Insufficient sender/receiver compartments in GSE202379 for topology analysis.")
}

expr_lookup <- expr_state %>%
  select(cell_state, gene, expr) %>%
  tidyr::pivot_wider(names_from = gene, values_from = expr)

score_rows <- list()
k <- 1L
for (s in senders$cell_state) {
  for (r in receivers$cell_state) {
    s_row <- expr_lookup[expr_lookup$cell_state == s, , drop = FALSE]
    r_row <- expr_lookup[expr_lookup$cell_state == r, , drop = FALSE]
    if (nrow(s_row) == 0 || nrow(r_row) == 0) next
    for (i in seq_len(nrow(lr_pairs))) {
      lig <- lr_pairs$ligand[i]
      rec <- lr_pairs$receptor[i]
      if (!(lig %in% colnames(s_row) && rec %in% colnames(r_row))) next
      s_expr <- as.numeric(s_row[[lig]][1])
      r_expr <- as.numeric(r_row[[rec]][1])
      score_rows[[k]] <- data.frame(
        sender_state = s,
        receiver_state = r,
        sender_compartment = state_comp$compartment[state_comp$cell_state == s][1],
        receiver_compartment = state_comp$compartment[state_comp$cell_state == r][1],
        ligand = lig,
        receptor = rec,
        axis = lr_pairs$axis[i],
        sender_expr = s_expr,
        receiver_expr = r_expr,
        interaction_score = s_expr * r_expr,
        stringsAsFactors = FALSE
      )
      k <- k + 1L
    }
  }
}

score_df <- bind_rows(score_rows)
if (nrow(score_df) == 0) stop("No LR interaction scores computed.")

topology_sr <- score_df %>%
  group_by(sender_state, receiver_state, sender_compartment, receiver_compartment) %>%
  summarize(total_score = sum(interaction_score, na.rm = TRUE), .groups = "drop")

topology_comp <- score_df %>%
  group_by(sender_compartment, receiver_compartment) %>%
  summarize(total_score = sum(interaction_score, na.rm = TRUE), .groups = "drop")

write_csv(lr_pairs, file.path(OUT_DATA_DIR, "communication_prespecified_lr_pairs.csv"))
write_csv(score_df, file.path(OUT_DATA_DIR, "GSE202379_communication_scores_detailed.csv"))
write_csv(topology_sr, file.path(OUT_DATA_DIR, "GSE202379_communication_topology_sender_receiver.csv"))
write_csv(topology_comp, file.path(OUT_DATA_DIR, "GSE202379_communication_topology_compartment.csv"))

fig_heat <- ggplot(topology_sr, aes(x = sender_state, y = receiver_state, fill = total_score)) +
  geom_tile() +
  scale_fill_viridis_c(option = "C") +
  labs(
    title = "GSE202379 communication topology (hypothesis-driven)",
    subtitle = "Sender-to-receiver scores across prespecified fibrogenic axes",
    x = "Sender state",
    y = "Receiver state",
    fill = "Score"
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  filename = file.path(OUT_FIG_DIR, "Fig8A_Communication_Topology_GSE202379.pdf"),
  plot = fig_heat, width = 10, height = 6
)

# ---------------- AH-side readiness audit (GSE236382) ----------------
ah_files <- list.files(DATA236, pattern = "\\.csv\\.gz$", full.names = TRUE)
ah_ready <- FALSE
ah_note <- ""

if (length(ah_files) == 0) {
  ah_note <- "GSE236382 files not found locally; AH-side communication not run."
} else {
  # GEO supplementary provides raw matrices without harmonized cell-state labels.
  # This step audits readiness and prevents over-claiming.
  ah_ready <- FALSE
  ah_note <- paste0(
    "GSE236382 raw matrices detected (n=", length(ah_files),
    "), but no harmonized cell-state annotation table is available in downloaded files. ",
    "AH-side communication was therefore not promoted to matched topology comparison in this run."
  )
}

audit_df <- data.frame(
  module = c("MASLD-side communication topology", "AH-side communication topology"),
  dataset = c("GSE202379", "GSE236382"),
  status = c("completed_hypothesis_driven", ifelse(ah_ready, "completed", "deferred_annotation_gap")),
  note = c(
    "Computed prespecified sender-receiver topology with fibrogenic receiving-niche focus.",
    ah_note
  ),
  stringsAsFactors = FALSE
)

write_csv(audit_df, file.path(OUT_TABLE_DIR, "communication_execution_audit.csv"))
writeLines(
  c(
    "Communication contextualization guardrail:",
    "These results provide supportive microenvironmental topology,",
    "not definitive causal ligand-receptor mechanisms."
  ),
  file.path(OUT_TABLE_DIR, "communication_guardrail.txt")
)

cat("Saved communication outputs and audit.\n")
cat("=== Script 16 complete ===\n")
