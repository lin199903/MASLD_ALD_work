##############################################################
# MASLD-ALD Study
# Script 13: scRNA/ST upgrade scaffold
#
# Purpose:
# 1) Lock prespecified dataset roles for orthogonal validation.
# 2) Export bulk-derived signatures for scRNA/ST projection.
# 3) Generate a reproducible execution-order checklist.
#
# This script does NOT claim wet-lab replacement and does NOT
# define the MetALD transcriptomic state directly.
##############################################################

ROOT_DIR <- "."
PROJ_DIR <- "MASLD_ALD"
OUT_DATA_DIR <- file.path(PROJ_DIR, "output", "data", "scst_signatures")
OUT_TABLE_DIR <- file.path(PROJ_DIR, "output", "tables")

dir.create(OUT_DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== Script 13: scRNA/ST upgrade scaffold ===\n")
cat("Project:", PROJ_DIR, "\n\n")

dataset_registry <- data.frame(
  dataset_id = c(
    "GSE136103", "GSE202379", "GSE236382",
    "GSE278662", "GSE292268", "GSE189600", "GSE255772"
  ),
  modality = c("scRNA-seq", "snRNA-seq", "scRNA-seq", "Spatial", "Spatial single-cell", "snRNA+snATAC", "scRNA-seq"),
  platform_note = c(
    "Human fibrosis reference atlas",
    "Human MASLD progression biopsies",
    "AH/ALD immune-focused single-cell data",
    "10x Visium spatial transcriptomics (AH)",
    "NanoString CosMx SMI (MASLD); not Visium",
    "Mixed human/mouse design; sensitivity only",
    "Optional ALD whole-liver single-cell expansion"
  ),
  assigned_role = c(
    "Core fibrosis module anchoring",
    "Core MASLD-side cell-state anchoring + pseudobulk",
    "AH immune hub localization support",
    "Core AH spatial contextualization",
    "MASLD spatial contextualization support",
    "Sensitivity-only cross-check",
    "Optional ALD communication rescue set"
  ),
  evidence_tier = c("core", "core", "support", "core", "support", "sensitivity", "optional"),
  stringsAsFactors = FALSE
)

find_local_hits <- function(dataset_id) {
  hits <- list.files(ROOT_DIR, pattern = dataset_id, recursive = TRUE, full.names = TRUE)
  hits
}

example_hits <- function(hits, n = 3) {
  if (length(hits) == 0) return("")
  paste(utils::head(normalizePath(hits, winslash = "/", mustWork = FALSE), n), collapse = " | ")
}

all_hits <- lapply(dataset_registry$dataset_id, find_local_hits)
dataset_registry$local_file_count <- vapply(all_hits, length, integer(1))
dataset_registry$local_example_paths <- vapply(all_hits, example_hits, character(1))
dataset_registry$is_locally_available <- dataset_registry$local_file_count > 0

registry_csv <- file.path(OUT_TABLE_DIR, "scst_dataset_registry.csv")
write.csv(dataset_registry, registry_csv, row.names = FALSE)
cat("Saved:", registry_csv, "\n")

registry_md <- file.path(OUT_TABLE_DIR, "scst_dataset_registry.md")
md_lines <- c(
  "# scRNA/ST Dataset Registry (Orthogonal Contextualization)",
  "",
  "This registry is prespecified for the Bulk -> scRNA/snRNA -> Spatial upgrade workflow.",
  "",
  "| Dataset | Modality | Role | Tier | Local files |",
  "|---|---|---|---|---|"
)
for (i in seq_len(nrow(dataset_registry))) {
  row_i <- dataset_registry[i, ]
  md_lines <- c(
    md_lines,
    paste0(
      "| ", row_i$dataset_id,
      " | ", row_i$modality,
      " | ", row_i$assigned_role,
      " | ", row_i$evidence_tier,
      " | ", row_i$local_file_count, " |"
    )
  )
}
writeLines(md_lines, registry_md, useBytes = TRUE)
cat("Saved:", registry_md, "\n")

read_gene_vector <- function(path) {
  if (!file.exists(path)) return(character(0))
  dat <- tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(dat) || !"gene" %in% names(dat)) return(character(0))
  unique(stats::na.omit(dat$gene))
}

shared_genes <- read_gene_vector(file.path(PROJ_DIR, "output", "data", "shared_DEGs.csv"))
masld_genes <- read_gene_vector(file.path(PROJ_DIR, "output", "data", "MASLD_only_DEGs.csv"))
ald_genes <- read_gene_vector(file.path(PROJ_DIR, "output", "data", "ALD_only_DEGs.csv"))

hub_masld_path <- file.path(PROJ_DIR, "output", "data", "hub_genes_MASLD.csv")
hub_masld <- if (file.exists(hub_masld_path)) {
  read.csv(hub_masld_path, stringsAsFactors = FALSE)
} else {
  data.frame()
}

brown_hub_genes <- if (nrow(hub_masld) > 0 && all(c("gene", "module") %in% names(hub_masld))) {
  unique(hub_masld$gene[hub_masld$module == "brown"])
} else {
  character(0)
}

brown_full_genes <- character(0)
wgcna_path <- file.path(PROJ_DIR, "output", "data", "WGCNA_MASLD.rds")
if (file.exists(wgcna_path)) {
  wgcna_obj <- tryCatch(readRDS(wgcna_path), error = function(e) NULL)
  if (!is.null(wgcna_obj) && !is.null(wgcna_obj$datExpr) && !is.null(wgcna_obj$net$colors)) {
    genes <- colnames(wgcna_obj$datExpr)
    colors <- wgcna_obj$net$colors
    if (length(genes) == length(colors)) {
      brown_full_genes <- unique(genes[colors == "brown"])
    }
  }
}

hub_interest <- c("AQP1", "LTBP2", "EFEMP1", "TREM2", "TYROBP", "IL10RA", "IL6R", "MRC1")

gene_sets <- list(
  BROWN_MODULE_FULL = brown_full_genes,
  BROWN_MODULE_HUB = brown_hub_genes,
  SHARED_DEG_COMPONENT = shared_genes,
  MASLD_ENRICHED_COMPONENT = masld_genes,
  AH_DOMINANT_IMMUNE_COMPONENT = ald_genes,
  PRESPECIFIED_HUB_INTEREST = hub_interest
)

write_gene_set <- function(name, genes) {
  path <- file.path(OUT_DATA_DIR, paste0(name, ".txt"))
  writeLines(unique(genes), path, useBytes = TRUE)
  path
}

out_paths <- vapply(names(gene_sets), function(nm) write_gene_set(nm, gene_sets[[nm]]), character(1))

gmt_path <- file.path(OUT_DATA_DIR, "scst_projection_signatures.gmt")
gmt_lines <- character(0)
for (nm in names(gene_sets)) {
  gs <- unique(gene_sets[[nm]])
  if (length(gs) == 0) next
  gmt_lines <- c(gmt_lines, paste(c(nm, "NA", gs), collapse = "\t"))
}
writeLines(gmt_lines, gmt_path, useBytes = TRUE)

sig_summary <- data.frame(
  gene_set = names(gene_sets),
  n_genes = vapply(gene_sets, length, integer(1)),
  output_path = unname(out_paths),
  stringsAsFactors = FALSE
)
sig_summary_csv <- file.path(OUT_TABLE_DIR, "scst_signature_summary.csv")
write.csv(sig_summary, sig_summary_csv, row.names = FALSE)

execution_order <- c(
  "Phase A: Lock bulk claims and evidence boundary",
  "- Shared fibrosis-centered architecture is the primary cross-disease claim.",
  "- MetALD relevance remains indirect boundary context, not direct transcriptomic definition.",
  "",
  "Phase B: Single-cell/single-nucleus anchoring",
  "- Core datasets: GSE136103 (fibrosis reference), GSE202379 (MASLD progression).",
  "- Support dataset: GSE236382 for AH immune-hub localization.",
  "",
  "Phase C: Pseudobulk and communication",
  "- Prioritize donor-by-cell-type pseudobulk support before communication analysis.",
  "- Communication analysis should be hypothesis-driven (fibrogenic receiving niche).",
  "",
  "Phase D: Spatial contextualization",
  "- Core AH spatial: GSE278662 (Visium).",
  "- Support MASLD spatial: GSE292268 (CosMx; cross-platform contextualization only).",
  "",
  "Guardrails:",
  "1) Orthogonal contextualization, not wet-lab replacement.",
  "2) Cross-study support, not matched same-patient validation.",
  "3) Do not over-extend to direct MetALD transcriptomic definition."
)
execution_path <- file.path(OUT_TABLE_DIR, "scst_execution_order.txt")
writeLines(execution_order, execution_path, useBytes = TRUE)

cat("Saved:", sig_summary_csv, "\n")
cat("Saved:", gmt_path, "\n")
cat("Saved:", execution_path, "\n\n")

cat("Signature sizes:\n")
print(sig_summary, row.names = FALSE)
cat("\nDataset availability summary:\n")
print(dataset_registry[, c("dataset_id", "evidence_tier", "local_file_count", "is_locally_available")], row.names = FALSE)

cat("\n=== Script 13 complete ===\n")
