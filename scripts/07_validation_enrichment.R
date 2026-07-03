##############################################################
# MASLD-ALD Study
# Script 07: GSE143318 validation + Enrichment analysis
##############################################################


library(limma)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(enrichplot)
library(dplyr)   # load last to avoid AnnotationDbi::select conflict

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"
tab_dir <- "MASLD_ALD/output/tables"
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# ════════════════════════════════════════════════════════════
# 1. Validate shared DEGs in GSE143318
# ════════════════════════════════════════════════════════════
cat("══ Validation in GSE143318 ══\n")

obj143 <- readRDS(file.path(out_dir, "GSE143318_processed.rds"))
expr143 <- as.matrix(obj143$expr)
pd143   <- obj143$pdata

cat("GSE143318 dims:", dim(expr143), "\n")
cat("Groups:\n"); print(table(pd143$group))

# Only AH vs Control for primary validation
pd_sub <- pd143[pd143$group %in% c("Control", "ALD_AH"), ]
expr_sub <- expr143[, pd_sub$sample_id]

design143 <- model.matrix(~ factor(pd_sub$group, levels=c("Control","ALD_AH")))
fit143 <- lmFit(expr_sub, design143)
fit143 <- eBayes(fit143)
tt143  <- topTable(fit143, coef=2, number=Inf, sort.by="P")
tt143$gene <- rownames(tt143)
tt143$sig  <- tt143$adj.P.Val < 0.05 & abs(tt143$logFC) >= log2(1.2)

cat("GSE143318 DEGs (AH vs Control):", sum(tt143$sig, na.rm=TRUE), "\n")

# Load primary results
deg_res   <- readRDS(file.path(out_dir, "DEG_results.rds"))
shared_degs <- deg_res$shared

# Replication rate in GSE143318
shared_in_143 <- tt143 %>%
  filter(gene %in% shared_degs) %>%
  filter(sig) %>%
  pull(gene)

# Direction consistency
shared_direction <- deg_res$shared_fc %>%
  filter(gene %in% shared_degs) %>%
  left_join(tt143 %>% select(gene, logFC_143 = logFC), by = "gene") %>%
  filter(!is.na(logFC_143)) %>%
  mutate(
    consistent_143 = sign(logFC_MASLD) == sign(logFC_143),
    direction_143  = case_when(
      logFC_MASLD > 0 & logFC_143 > 0 ~ "Both_Up",
      logFC_MASLD < 0 & logFC_143 < 0 ~ "Both_Down",
      TRUE ~ "Discordant"
    )
  )

cat("Shared DEGs covered in GSE143318:", nrow(shared_direction), "\n")
cat("Replicated (FDR<0.05, FC>1.2):", length(shared_in_143), "\n")
rep_rate <- round(100 * length(shared_in_143) / length(shared_degs), 1)
cat("Replication rate:", rep_rate, "%\n")
cat("Direction consistent (vs MASLD):\n")
print(table(shared_direction$direction_143))

write.csv(shared_direction,
          file.path(out_dir, "GSE143318_validation_shared_DEGs.csv"),
          row.names = FALSE)

# ════════════════════════════════════════════════════════════
# 2. Enrichment analysis (GO BP + KEGG)
# ════════════════════════════════════════════════════════════
enrich_genes <- function(genes, label, ont = "BP") {
  cat("\n── Enrichment:", label, "(", length(genes), "genes) ──\n")
  entrez <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
  if (nrow(entrez) == 0) { cat("No Entrez IDs found\n"); return(NULL) }

  res <- enrichGO(
    gene          = entrez$ENTREZID,
    OrgDb         = org.Hs.eg.db,
    ont           = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    readable      = TRUE
  )
  if (is.null(res) || nrow(res) == 0) { cat("No significant terms\n"); return(NULL) }
  cat("Significant GO terms:", nrow(res), "\n")
  cat("Top 5:\n"); print(res@result[1:5, c("Description","GeneRatio","p.adjust")])
  res
}

enrich_kegg <- function(genes, label) {
  cat("\n── KEGG:", label, "──\n")
  entrez <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
  if (nrow(entrez) == 0) return(NULL)
  res <- enrichKEGG(
    gene          = entrez$ENTREZID,
    organism      = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05
  )
  if (is.null(res) || nrow(res) == 0) return(NULL)
  cat("KEGG pathways:", nrow(res), "\n")
  cat("Top 5:\n"); print(res@result[1:5, c("Description","GeneRatio","p.adjust")])
  res
}

# Shared DEGs
go_shared   <- enrich_genes(shared_degs, "Shared_DEGs")
kegg_shared <- enrich_kegg(shared_degs,  "Shared_DEGs")

# MASLD-only DEGs
go_masld    <- enrich_genes(deg_res$masld_only, "MASLD_only")
kegg_masld  <- enrich_kegg(deg_res$masld_only,  "MASLD_only")

# ALD-only DEGs
go_ald      <- enrich_genes(deg_res$ald_only, "ALD_only")
kegg_ald    <- enrich_kegg(deg_res$ald_only,  "ALD_only")

# ════════════════════════════════════════════════════════════
# 3. Figures �?Dotplots for enrichment
# ════════════════════════════════════════════════════════════
save_dotplot <- function(enrich_obj, title, filename, top_n = 15) {
  if (is.null(enrich_obj) || nrow(enrich_obj) == 0) return(invisible(NULL))
  p <- dotplot(enrich_obj, showCategory = top_n, title = title) +
    theme(axis.text.y = element_text(size = 8))
  ggsave(file.path(fig_dir, filename), p, width = 9, height = 7)
  cat("Saved:", filename, "\n")
}

save_dotplot(go_shared,   "GO BP �?Shared MASLD+ALD DEGs",      "dotplot_GO_shared.pdf")
save_dotplot(kegg_shared, "KEGG �?Shared MASLD+ALD DEGs",        "dotplot_KEGG_shared.pdf")
save_dotplot(go_masld,    "GO BP �?MASLD-specific DEGs",         "dotplot_GO_MASLD_only.pdf")
save_dotplot(go_ald,      "GO BP �?ALD-specific DEGs",           "dotplot_GO_ALD_only.pdf")
save_dotplot(kegg_masld,  "KEGG �?MASLD-specific DEGs",          "dotplot_KEGG_MASLD_only.pdf")
save_dotplot(kegg_ald,    "KEGG �?ALD-specific DEGs",            "dotplot_KEGG_ALD_only.pdf")

# ════════════════════════════════════════════════════════════
# 4. Summary tables for manuscript
# ════════════════════════════════════════════════════════════
safe_write <- function(obj, path) {
  if (!is.null(obj) && nrow(obj) > 0)
    write.csv(obj@result, path, row.names = FALSE)
}
safe_write(go_shared,   file.path(tab_dir, "GO_shared.csv"))
safe_write(kegg_shared, file.path(tab_dir, "KEGG_shared.csv"))
safe_write(go_masld,    file.path(tab_dir, "GO_MASLD_only.csv"))
safe_write(go_ald,      file.path(tab_dir, "GO_ALD_only.csv"))
safe_write(kegg_masld,  file.path(tab_dir, "KEGG_MASLD_only.csv"))
safe_write(kegg_ald,    file.path(tab_dir, "KEGG_ALD_only.csv"))

# Validation summary table
val_summary <- data.frame(
  analysis           = "GSE143318 validation",
  dataset            = "GSE143318 (AH vs Control, RNA-seq)",
  n_tested           = length(shared_degs),
  n_covered          = nrow(shared_direction),
  n_replicated       = length(shared_in_143),
  replication_pct    = rep_rate,
  direction_BothUp   = sum(shared_direction$direction_143 == "Both_Up",   na.rm=TRUE),
  direction_BothDown = sum(shared_direction$direction_143 == "Both_Down", na.rm=TRUE),
  direction_Discordant = sum(shared_direction$direction_143 == "Discordant", na.rm=TRUE)
)
write.csv(val_summary, file.path(tab_dir, "validation_summary.csv"), row.names=FALSE)
cat("\nValidation summary:\n"); print(val_summary)

cat("\n�?Script 07 complete.\n")
