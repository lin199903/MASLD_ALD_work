##############################################################
# MASLD–ALD Study
# Script 05: WGCNA Module Analysis �?MASLD and ALD
#            + Shared/specific module identification
##############################################################


library(WGCNA)
library(dplyr)
library(ggplot2)
library(pheatmap)

options(stringsAsFactors = FALSE)
enableWGCNAThreads(nThreads = 4)

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"

# ════════════════════════════════════════════════════════════
# Helper: run WGCNA (adapted from existing project scripts)
# ════════════════════════════════════════════════════════════
run_wgcna <- function(expr_mat, label, soft_power = NULL,
                      min_module_size = 30,
                      merge_cut_height = 0.25) {
  cat("\n══ WGCNA:", label, "══\n")

  # Transpose: samples × genes
  datExpr <- t(expr_mat)

  # Remove low-variance genes (keep top 5000 by MAD)
  mads <- apply(datExpr, 2, mad, na.rm = TRUE)
  top_genes <- names(sort(mads, decreasing = TRUE))[1:min(5000, ncol(datExpr))]
  datExpr <- datExpr[, top_genes]
  cat("Genes for WGCNA:", ncol(datExpr), "| Samples:", nrow(datExpr), "\n")

  # Goodness of genes
  gsg <- goodSamplesGenes(datExpr, verbose = 3)
  if (!gsg$allOK) {
    datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
    cat("After QC:", nrow(datExpr), "samples,", ncol(datExpr), "genes\n")
  }

  # Pick soft-thresholding power if not supplied
  if (is.null(soft_power)) {
    powers <- c(1:10, seq(12, 20, by = 2))
    sft <- pickSoftThreshold(datExpr, powerVector = powers,
                             networkType = "signed hybrid",
                             verbose = 0)
    fit_idx <- which(sft$fitIndices[, "SFT.R.sq"] > 0.85)[1]
    soft_power <- if (!is.na(fit_idx)) sft$fitIndices[fit_idx, "Power"] else 6
    cat("Selected soft power:", soft_power, "\n")
  }

  # Block-wise network construction
  net <- blockwiseModules(
    datExpr,
    power             = soft_power,
    networkType       = "signed hybrid",
    TOMType           = "signed",
    minModuleSize     = min_module_size,
    mergeCutHeight    = merge_cut_height,
    numericLabels     = FALSE,
    pamRespectsDendro = FALSE,
    maxBlockSize      = 5000,
    verbose           = 3
  )

  cat("Modules found:", length(unique(net$colors)) - 1, "(excl grey)\n")
  print(table(net$colors))

  # Hub genes: genes with highest module membership
  MEs <- net$MEs
  mm  <- cor(datExpr, MEs, use = "p")
  hub_list <- lapply(setdiff(names(net$MEs), "MEgrey"), function(me) {
    mod_color <- sub("ME", "", me)
    mod_genes <- names(net$colors[net$colors == mod_color])
    mm_vals   <- mm[mod_genes, me]
    data.frame(
      gene     = names(sort(abs(mm_vals), decreasing = TRUE))[1:min(10, length(mod_genes))],
      module   = mod_color,
      MM       = sort(abs(mm_vals), decreasing = TRUE)[1:min(10, length(mod_genes))],
      disease  = label
    )
  })
  hub_df <- bind_rows(hub_list)

  list(net = net, datExpr = datExpr, MEs = MEs, mm = mm,
       hub_genes = hub_df, soft_power = soft_power,
       gene_colors = net$colors, label = label)
}

# ════════════════════════════════════════════════════════════
# 1. WGCNA on MASLD (GSE135251)
# ════════════════════════════════════════════════════════════
masld_obj <- readRDS(file.path(out_dir, "GSE135251_MASLD_prepared.rds"))
expr_masld <- as.matrix(masld_obj$expr)
if (max(expr_masld, na.rm=TRUE) > 50) expr_masld <- log2(expr_masld + 1)

wgcna_masld <- run_wgcna(expr_masld, label = "MASLD", soft_power = 8)
saveRDS(wgcna_masld, file.path(out_dir, "WGCNA_MASLD.rds"))

# ════════════════════════════════════════════════════════════
# 2. WGCNA on ALD (GSE28619)
# ════════════════════════════════════════════════════════════
ald_obj  <- readRDS(file.path(out_dir, "GSE28619_processed.rds"))
expr_ald <- as.matrix(ald_obj$expr)

wgcna_ald <- run_wgcna(expr_ald, label = "ALD", soft_power = 6)
saveRDS(wgcna_ald, file.path(out_dir, "WGCNA_ALD.rds"))

# ════════════════════════════════════════════════════════════
# 3. Module preservation analysis (MASLD modules in ALD)
# ════════════════════════════════════════════════════════════
cat("\n══ Module Preservation ══\n")
multiExpr <- list(
  MASLD = list(data = wgcna_masld$datExpr),
  ALD   = list(data = wgcna_ald$datExpr[,
                intersect(colnames(wgcna_ald$datExpr),
                          colnames(wgcna_masld$datExpr))])
)
multiColor <- list(MASLD = wgcna_masld$gene_colors[
  intersect(names(wgcna_masld$gene_colors), colnames(multiExpr$ALD$data))
])

# Ensure gene overlap
common_genes <- intersect(colnames(wgcna_masld$datExpr),
                           colnames(wgcna_ald$datExpr))
cat("Common genes for preservation:", length(common_genes), "\n")

if (length(common_genes) >= 200) {
  mp <- modulePreservation(
    multiData    = list(
      MASLD = list(data = wgcna_masld$datExpr[, common_genes]),
      ALD   = list(data = wgcna_ald$datExpr[, common_genes])
    ),
    multiColor   = list(MASLD = wgcna_masld$gene_colors[common_genes]),
    dataIsExpr   = TRUE,
    referenceNetworks = 1,
    testNetworks = 2,
    nPermutations = 200,
    randomSeed   = 42,
    verbose      = 1
  )
  saveRDS(mp, file.path(out_dir, "module_preservation.rds"))

  # Classify modules by preservation Z-summary
  z_sum  <- mp$preservation$Z$ref.MASLD$inColumnsAlsoPresentIn.ALD[, "Zsummary.pres"]
  pres_df <- data.frame(
    module = names(z_sum),
    Zsummary = z_sum
  ) %>% filter(module != "gold", module != "grey") %>%
    mutate(
      preservation_class = case_when(
        Zsummary > 10 ~ "Strongly_preserved",   # shared axis
        Zsummary > 2  ~ "Moderately_preserved",
        TRUE          ~ "Not_preserved"          # MASLD-specific
      )
    ) %>%
    arrange(desc(Zsummary))

  cat("\nModule preservation summary:\n")
  print(preservation_class_table <- table(pres_df$preservation_class))
  write.csv(pres_df, file.path(out_dir, "module_preservation_summary.csv"),
            row.names = FALSE)
} else {
  cat("Insufficient common genes for preservation. Skipping.\n")
}

# ════════════════════════════════════════════════════════════
# 4. Shared hub genes across MASLD and ALD networks
# ════════════════════════════════════════════════════════════
hub_masld <- wgcna_masld$hub_genes$gene
hub_ald   <- wgcna_ald$hub_genes$gene
shared_hub <- intersect(hub_masld, hub_ald)
cat("\nShared hub genes:", length(shared_hub), "\n")
cat(shared_hub, "\n")

hub_annotation <- data.frame(
  gene     = unique(c(hub_masld, hub_ald)),
  in_MASLD = unique(c(hub_masld, hub_ald)) %in% hub_masld,
  in_ALD   = unique(c(hub_masld, hub_ald)) %in% hub_ald,
  shared   = unique(c(hub_masld, hub_ald)) %in% shared_hub
)
write.csv(hub_annotation, file.path(out_dir, "hub_gene_annotation.csv"),
          row.names = FALSE)

# ════════════════════════════════════════════════════════════
# 5. MetALD boundary score (module eigengene projection)
# ════════════════════════════════════════════════════════════
# Strategy: use the shared/preserved modules' eigengenes as a
# "common inflammatory axis" score. MetALD = high on both axes.
# This requires a combined expression matrix with both diseases.

cat("\n══ MetALD Boundary Score ══\n")
# Find the preserved MASLD modules
if (exists("pres_df")) {
  preserved_modules <- pres_df %>%
    filter(preservation_class == "Strongly_preserved") %>%
    pull(module)
  cat("Strongly preserved modules:", paste(preserved_modules, collapse=", "), "\n")

  # Extract hub genes from preserved modules
  shared_module_genes <- wgcna_masld$hub_genes %>%
    filter(module %in% preserved_modules) %>%
    pull(gene)
  cat("Hub genes from preserved modules:", length(shared_module_genes), "\n")

  write.csv(data.frame(gene = shared_module_genes, source = "MASLD_preserved_modules"),
            file.path(out_dir, "MetALD_boundary_candidate_genes.csv"),
            row.names = FALSE)
}

cat("\n�?Script 05 complete.\n")
