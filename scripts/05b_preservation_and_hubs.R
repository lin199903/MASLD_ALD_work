##############################################################
# MASLD-ALD Study
# Script 05b: Module preservation + hub gene extraction
#             (runs after 05_WGCNA_and_intersection.R saves RDS files)
##############################################################


library(WGCNA)
library(dplyr)

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"

wgcna_masld <- readRDS(file.path(out_dir, "WGCNA_MASLD.rds"))
wgcna_ald   <- readRDS(file.path(out_dir, "WGCNA_ALD.rds"))

cat("MASLD modules:", length(unique(wgcna_masld$gene_colors)) - 1, "\n")
cat("ALD modules:  ", length(unique(wgcna_ald$gene_colors)) - 1, "\n")
cat("MASLD module sizes:\n"); print(table(wgcna_masld$gene_colors))
cat("ALD module sizes:\n");   print(table(wgcna_ald$gene_colors))

# ── Common genes for preservation ────────────────────────────
common_genes <- intersect(colnames(wgcna_masld$datExpr),
                           colnames(wgcna_ald$datExpr))
cat("\nCommon genes:", length(common_genes), "\n")

# ── Module preservation ───────────────────────────────────────
if (length(common_genes) >= 100) {
  mp <- modulePreservation(
    multiData = list(
      MASLD = list(data = wgcna_masld$datExpr[, common_genes]),
      ALD   = list(data = wgcna_ald$datExpr[, common_genes])
    ),
    multiColor = list(
      MASLD = wgcna_masld$gene_colors[common_genes]
    ),
    dataIsExpr       = TRUE,
    referenceNetworks = 1,
    testNetworks     = 2,
    nPermutations    = 200,
    randomSeed       = 42,
    verbose          = 1
  )
  saveRDS(mp, file.path(out_dir, "module_preservation.rds"))

  # Extract Z-summary �?handle different return structures
  z_obj <- mp$preservation$Z$ref.MASLD$inColumnsAlsoPresentIn.ALD
  cat("Z object class:", class(z_obj), "\n")
  cat("Z object dim:", dim(z_obj), "\n")
  cat("Z columns:", paste(colnames(z_obj), collapse=", "), "\n")

  # Zsummary column name may vary
  zsumcol <- grep("Zsummary", colnames(z_obj), value = TRUE)[1]
  if (is.na(zsumcol)) zsumcol <- colnames(z_obj)[ncol(z_obj)]

  pres_df <- data.frame(
    module   = rownames(z_obj),
    Zsummary = z_obj[, zsumcol]
  ) %>%
    filter(!module %in% c("gold", "grey")) %>%
    mutate(
      preservation_class = case_when(
        Zsummary > 10 ~ "Strongly_preserved",
        Zsummary > 2  ~ "Moderately_preserved",
        TRUE          ~ "Not_preserved"
      )
    ) %>%
    arrange(desc(Zsummary))

  cat("\nModule preservation:\n")
  print(pres_df)
  cat("\nSummary:\n")
  print(table(pres_df$preservation_class))
  write.csv(pres_df, file.path(out_dir, "module_preservation_summary.csv"),
            row.names = FALSE)
} else {
  cat("Insufficient common genes, skipping preservation\n")
}

# ── Hub gene extraction ───────────────────────────────────────
extract_hubs <- function(wgcna_obj, top_n = 20) {
  datExpr <- wgcna_obj$datExpr
  MEs     <- wgcna_obj$MEs
  colors  <- wgcna_obj$gene_colors
  label   <- wgcna_obj$label

  mm <- cor(datExpr, MEs, use = "p")

  hub_list <- lapply(setdiff(colnames(MEs), "MEgrey"), function(me) {
    mod_color <- sub("ME", "", me)
    mod_genes <- names(colors[colors == mod_color])
    if (length(mod_genes) == 0) return(NULL)
    mm_vals   <- mm[mod_genes, me, drop = TRUE]
    top_genes <- names(sort(abs(mm_vals), decreasing = TRUE))[1:min(top_n, length(mod_genes))]
    data.frame(
      gene    = top_genes,
      module  = mod_color,
      MM      = abs(mm_vals[top_genes]),
      disease = label,
      stringsAsFactors = FALSE
    )
  })
  bind_rows(hub_list)
}

hub_masld <- extract_hubs(wgcna_masld)
hub_ald   <- extract_hubs(wgcna_ald)

cat("\nMASLD hub genes (top per module):\n")
print(hub_masld %>% group_by(module) %>% slice(1:3) %>% select(module, gene, MM))
cat("\nALD hub genes (top per module):\n")
print(hub_ald %>% group_by(module) %>% slice(1:3) %>% select(module, gene, MM))

# Shared hub genes
shared_hub <- intersect(hub_masld$gene, hub_ald$gene)
cat("\nShared hub genes (", length(shared_hub), "):\n")
cat(paste(shared_hub, collapse=", "), "\n")

hub_annotation <- data.frame(
  gene     = unique(c(hub_masld$gene, hub_ald$gene)),
  in_MASLD = unique(c(hub_masld$gene, hub_ald$gene)) %in% hub_masld$gene,
  in_ALD   = unique(c(hub_masld$gene, hub_ald$gene)) %in% hub_ald$gene,
  shared   = unique(c(hub_masld$gene, hub_ald$gene)) %in% shared_hub,
  stringsAsFactors = FALSE
)

write.csv(hub_masld,       file.path(out_dir, "hub_genes_MASLD.csv"), row.names = FALSE)
write.csv(hub_ald,         file.path(out_dir, "hub_genes_ALD.csv"),   row.names = FALSE)
write.csv(hub_annotation,  file.path(out_dir, "hub_gene_annotation.csv"), row.names = FALSE)
write.csv(data.frame(gene = shared_hub),
          file.path(out_dir, "shared_hub_genes.csv"), row.names = FALSE)

# ── Cross-reference: DEG �?shared hub genes ──────────────────
deg_res <- readRDS(file.path(out_dir, "DEG_results.rds"))
shared_degs <- deg_res$shared

overlap_deg_hub <- intersect(shared_degs, shared_hub)
cat("\nShared DEGs �?shared hub genes:", length(overlap_deg_hub), "\n")
cat(paste(overlap_deg_hub, collapse=", "), "\n")

write.csv(data.frame(gene = overlap_deg_hub),
          file.path(out_dir, "priority_genes_DEG_hub_overlap.csv"),
          row.names = FALSE)

cat("\n�?Script 05b complete.\n")
