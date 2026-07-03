##############################################################
# MASLD-ALD Study
# Script 19: GSE236382 targeted extraction + annotation + AH topology
#
# Goal:
# - Build a harmonized compartment layer from raw GSE236382 matrices
# - Compute AH-side hypothesis-driven communication topology
# - Provide Figure 7D-ready output
##############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
})

ROOT_DIR <- "."
PROJ_DIR <- "MASLD_ALD"
DATA236_DIR <- file.path(PROJ_DIR, "output", "data", "scst_core", "GSE236382")
OUT_DATA_DIR <- file.path(PROJ_DIR, "output", "data", "scst_results")
OUT_FIG_DIR <- file.path(PROJ_DIR, "output", "figures")
OUT_TABLE_DIR <- file.path(PROJ_DIR, "output", "tables")

dir.create(OUT_DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== Script 19: GSE236382 annotation + AH topology ===\n")

files236 <- list.files(DATA236_DIR, pattern = "\\.csv\\.gz$", full.names = TRUE)
if (length(files236) == 0) {
  stop("No GSE236382 csv.gz files found in ", DATA236_DIR)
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

marker_sets <- list(
  macrophage = c("LST1", "TYROBP", "FCER1G", "CD68", "CSF1R", "MARCO", "C1QC", "TREM2", "MRC1"),
  neutrophil = c("S100A8", "S100A9", "FCGR3B", "CSF3R", "CXCR2"),
  lymphoid = c("CD3D", "CD3E", "TRBC1", "NKG7", "MS4A1", "CD79A"),
  cholangiocyte = c("KRT19", "KRT7", "EPCAM", "SOX9", "MUC1"),
  fibro_hsc = c("COL1A1", "COL1A2", "RGS5", "PDGFRB", "ACTA2", "TAGLN", "DCN", "LTBP2", "DES"),
  endothelial = c("PECAM1", "VWF", "KDR", "EMCN", "RAMP2", "ESAM"),
  hepatocyte = c("ALB", "TTR", "APOA1", "APOB", "CYP3A4", "HNF4A")
)

target_genes <- unique(c(unlist(marker_sets), lr_pairs$ligand, lr_pairs$receptor, "IL10RA", "IL6R"))
target_idx <- setNames(seq_along(target_genes), target_genes)

extract_targeted <- function(file_gz, target_genes, target_idx) {
  con <- gzfile(file_gz, open = "rt")
  on.exit(close(con), add = TRUE)

  header <- readLines(con, n = 1)
  if (length(header) == 0) stop("Empty file: ", file_gz)
  h <- strsplit(header, ",", fixed = TRUE)[[1]]
  cell_ids <- gsub("\"", "", h[-1])

  mat <- matrix(
    0,
    nrow = length(target_genes),
    ncol = length(cell_ids),
    dimnames = list(target_genes, cell_ids)
  )
  found <- rep(FALSE, length(target_genes))

  repeat {
    lines <- readLines(con, n = 2000)
    if (length(lines) == 0) break

    for (ln in lines) {
      pos <- regexpr(",", ln, fixed = TRUE)[1]
      if (pos < 2) next
      g <- gsub("\"", "", substr(ln, 1, pos - 1))
      idx <- unname(target_idx[g])
      if (is.na(idx)) next

      vals <- strsplit(substr(ln, pos + 1, nchar(ln)), ",", fixed = TRUE)[[1]]
      num <- suppressWarnings(as.numeric(vals))
      if (length(num) != length(cell_ids)) {
        num <- suppressWarnings(as.numeric(gsub("\"", "", vals)))
      }
      if (length(num) == length(cell_ids)) {
        num[is.na(num)] <- 0
        mat[idx, ] <- num
        found[idx] <- TRUE
      }
    }
    if (all(found)) break
  }

  list(mat = mat, found = target_genes[found], missing = target_genes[!found], n_cells = length(cell_ids))
}

all_mats <- list()
qc_rows <- list()
k <- 1L

for (f in files236) {
  sid <- sub("\\.csv\\.gz$", "", basename(f))
  cat("Extracting targeted genes from:", sid, "\n")
  ex <- extract_targeted(f, target_genes, target_idx)

  colnames(ex$mat) <- paste0(sid, "_", colnames(ex$mat))
  all_mats[[k]] <- ex$mat
  qc_rows[[k]] <- data.frame(
    sample_id = sid,
    n_cells = ex$n_cells,
    n_target_found = length(ex$found),
    n_target_missing = length(ex$missing),
    missing_genes = paste(ex$missing, collapse = "|"),
    stringsAsFactors = FALSE
  )
  k <- k + 1L
}

mat_all <- do.call(cbind, all_mats)
qc_df <- bind_rows(qc_rows)

write_csv(qc_df, file.path(OUT_DATA_DIR, "GSE236382_targeted_extraction_qc.csv"))

cell_meta <- data.frame(
  cell_id = colnames(mat_all),
  sample_id = sub("^(GSM[0-9]+_ALD[0-9]+)_.*$", "\\1", colnames(mat_all)),
  stringsAsFactors = FALSE
)

lib_size <- colSums(mat_all)
lib_size[lib_size <= 0] <- 1
expr <- log1p(t(t(mat_all) / lib_size) * 1e4)

score_one <- function(gset) {
  g <- intersect(gset, rownames(expr))
  if (length(g) < 2) return(rep(NA_real_, ncol(expr)))
  colMeans(expr[g, , drop = FALSE], na.rm = TRUE)
}

score_df <- tibble(
  cell_id = colnames(expr),
  score_macrophage = score_one(marker_sets$macrophage),
  score_neutrophil = score_one(marker_sets$neutrophil),
  score_lymphoid = score_one(marker_sets$lymphoid),
  score_cholangiocyte = score_one(marker_sets$cholangiocyte),
  score_fibro_hsc = score_one(marker_sets$fibro_hsc),
  score_endothelial = score_one(marker_sets$endothelial),
  score_hepatocyte = score_one(marker_sets$hepatocyte)
) %>%
  left_join(cell_meta, by = "cell_id")

score_mat <- score_df %>%
  select(starts_with("score_")) %>%
  as.matrix()

top_idx <- apply(score_mat, 1, function(x) order(x, decreasing = TRUE)[1])
top_val <- apply(score_mat, 1, max, na.rm = TRUE)
second_val <- apply(score_mat, 1, function(x) {
  ox <- sort(x, decreasing = TRUE)
  if (length(ox) < 2) return(NA_real_)
  ox[2]
})

top_name <- colnames(score_mat)[top_idx]
top_name <- sub("^score_", "", top_name)

assigned <- ifelse(top_val < 0.08 | (top_val - second_val) < 0.01, "other", top_name)

map_comp <- function(x) {
  if (x == "macrophage") return("Macrophage/Kupffer")
  if (x == "neutrophil") return("Neutrophil")
  if (x == "lymphoid") return("Lymphoid")
  if (x == "cholangiocyte") return("Cholangiocyte")
  if (x == "fibro_hsc") return("Fibroblast/HSC")
  if (x == "endothelial") return("Endothelial/Portal")
  if (x == "hepatocyte") return("Hepatocyte")
  "Other"
}

score_df$assigned_state <- assigned
score_df$assigned_compartment <- vapply(assigned, map_comp, character(1))
score_df$top_score <- top_val
score_df$second_score <- second_val

write_csv(score_df, file.path(OUT_DATA_DIR, "GSE236382_cell_annotation_scores.csv"))

comp_summary <- score_df %>%
  count(assigned_compartment, sort = TRUE)
write_csv(comp_summary, file.path(OUT_DATA_DIR, "GSE236382_cell_compartment_counts.csv"))

# Expression by compartment for LR scoring
valid_comp <- score_df %>%
  filter(assigned_compartment != "Other") %>%
  pull(cell_id)

if (length(valid_comp) < 100) {
  stop("Too few annotated cells in GSE236382 after scoring.")
}

anno_lookup <- score_df %>%
  select(cell_id, assigned_compartment)

expr_comp <- lapply(unique(anno_lookup$assigned_compartment), function(cp) {
  ids <- anno_lookup$cell_id[anno_lookup$assigned_compartment == cp]
  if (length(ids) == 0) return(NULL)
  vals <- rowMeans(expr[, ids, drop = FALSE], na.rm = TRUE)
  data.frame(compartment = cp, gene = names(vals), expr = as.numeric(vals), stringsAsFactors = FALSE)
}) %>%
  bind_rows()

senders <- unique(expr_comp$compartment[expr_comp$compartment %in% c(
  "Macrophage/Kupffer", "Cholangiocyte", "Endothelial/Portal", "Hepatocyte", "Neutrophil", "Lymphoid"
)])

receivers_target <- c("Fibroblast/HSC", "Cholangiocyte")
receivers <- unique(expr_comp$compartment[expr_comp$compartment %in% receivers_target])
receiver_mode <- if (length(receivers) > 0) "fibrogenic_receiver_mode" else "immune_receiver_fallback"
if (length(receivers) == 0) {
  receivers <- unique(expr_comp$compartment[expr_comp$compartment %in% c("Macrophage/Kupffer", "Lymphoid", "Neutrophil")])
}

expr_wide <- expr_comp %>%
  pivot_wider(names_from = gene, values_from = expr)

rows <- list()
r <- 1L
for (s in senders) {
  s_row <- expr_wide[expr_wide$compartment == s, , drop = FALSE]
  if (nrow(s_row) == 0) next
  for (rcv in receivers) {
    r_row <- expr_wide[expr_wide$compartment == rcv, , drop = FALSE]
    if (nrow(r_row) == 0) next
    for (i in seq_len(nrow(lr_pairs))) {
      lig <- lr_pairs$ligand[i]
      rec <- lr_pairs$receptor[i]
      if (!(lig %in% colnames(s_row) && rec %in% colnames(r_row))) next
      s_expr <- as.numeric(s_row[[lig]][1])
      r_expr <- as.numeric(r_row[[rec]][1])
      rows[[r]] <- data.frame(
        sender_compartment = s,
        receiver_compartment = rcv,
        ligand = lig,
        receptor = rec,
        axis = lr_pairs$axis[i],
        sender_expr = s_expr,
        receiver_expr = r_expr,
        interaction_score = s_expr * r_expr,
        stringsAsFactors = FALSE
      )
      r <- r + 1L
    }
  }
}

if (length(rows) == 0) {
  stop("No AH-side LR interaction scores computed in GSE236382.")
}

comm_df <- bind_rows(rows)
topo <- comm_df %>%
  group_by(sender_compartment, receiver_compartment) %>%
  summarize(total_score = sum(interaction_score, na.rm = TRUE), .groups = "drop")

write_csv(comm_df, file.path(OUT_DATA_DIR, "GSE236382_communication_scores_detailed.csv"))
write_csv(topo, file.path(OUT_DATA_DIR, "GSE236382_communication_topology_compartment.csv"))

fig <- ggplot(topo, aes(x = sender_compartment, y = receiver_compartment, fill = total_score)) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_viridis_c(option = "C") +
  labs(
    title = "GSE236382 AH-side communication topology",
    subtitle = paste("Hypothesis-driven; mode:", receiver_mode),
    x = "Sender compartment",
    y = "Receiver compartment",
    fill = "Score"
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))

ggsave(file.path(OUT_FIG_DIR, "Fig7D_Communication_Topology_GSE236382.pdf"), fig, width = 8.8, height = 4.8)

audit_lines <- c(
  "GSE236382 annotation and communication audit:",
  paste0("- Files processed: ", length(files236)),
  paste0("- Receiver mode: ", receiver_mode),
  paste0("- Sender compartments: ", paste(sort(unique(topo$sender_compartment)), collapse = ", ")),
  paste0("- Receiver compartments: ", paste(sort(unique(topo$receiver_compartment)), collapse = ", ")),
  "- Interpretation: supportive AH-side topology contextualization; non-causal."
)
writeLines(audit_lines, file.path(OUT_TABLE_DIR, "GSE236382_annotation_comm_audit.txt"))

comm_audit <- data.frame(
  module = c("MASLD-side communication topology", "AH-side communication topology"),
  dataset = c("GSE202379", "GSE236382"),
  status = c("completed_hypothesis_driven", "completed_targeted_annotation"),
  note = c(
    "Computed prespecified sender-receiver topology with fibrogenic receiving-niche focus.",
    paste0(
      "Built marker-scored compartment annotation from targeted-gene extraction of 5 raw matrices; ",
      "computed AH-side prespecified sender-receiver topology in ", receiver_mode,
      " mode (supportive contextualization, non-causal)."
    )
  ),
  stringsAsFactors = FALSE
)
write_csv(comm_audit, file.path(OUT_TABLE_DIR, "communication_execution_audit.csv"))

cat("Saved outputs:\n")
cat(" - GSE236382_cell_annotation_scores.csv\n")
cat(" - GSE236382_cell_compartment_counts.csv\n")
cat(" - GSE236382_communication_topology_compartment.csv\n")
cat(" - Fig7D_Communication_Topology_GSE236382.pdf\n")
cat("=== Script 19 complete ===\n")
