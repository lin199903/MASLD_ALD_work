##############################################################
# MASLD-ALD Study
# Script 11: Direct MASLD vs ALD contrast (cross-platform)
#   - MASLD: GSE135251 (RNA-seq)
#   - ALD:   GSE103580 (microarray, ALD stages pooled)
# Method:
#   1) Normalize each dataset to comparable scale
#   2) Per-gene z-score within each dataset
#   3) ComBat batch correction
#   4) limma contrasts + module-level fgsea projection
##############################################################


suppressMessages({
  library(GEOquery)
  library(limma)
  library(sva)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(fgsea)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"
tab_dir <- "MASLD_ALD/output/tables"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

logcpm_normalize <- function(mat) {
  libsize <- colSums(mat, na.rm = TRUE)
  log2(t(t(mat) / pmax(libsize, 1) * 1e6) + 1)
}

zscore_rows <- function(mat) {
  z <- t(scale(t(mat)))
  z[is.na(z)] <- 0
  z
}

load_gse103580 <- function(out_dir) {
  cache_file <- file.path(out_dir, "GSE103580_results.rds")
  probe_map_file <- file.path(out_dir, "GPL13667_probe_map.csv")

  if (file.exists(cache_file)) {
    obj <- readRDS(cache_file)
    expr <- NULL
    pd <- NULL

    if ("expr_gene" %in% names(obj)) expr <- as.matrix(obj$expr_gene)
    if ("expr103_gene" %in% names(obj)) expr <- as.matrix(obj$expr103_gene)
    if ("pd" %in% names(obj)) pd <- obj$pd
    if ("pd103" %in% names(obj)) pd <- obj$pd103

    if (!is.null(expr) && !is.null(pd)) {
      cat("Loaded GSE103580 from local cache.\n")
      return(list(expr = expr, pd = pd))
    }
  }

  cat("Cache missing/incomplete; downloading GSE103580 from GEO...\n")
  gse <- getGEO("GSE103580", GSEMatrix = TRUE, getGPL = FALSE)
  obj <- gse[[1]]
  pd <- pData(obj)
  expr <- exprs(obj)

  if (!("disease status:ch1" %in% colnames(pd))) {
    stop("GSE103580 metadata missing 'disease status:ch1'")
  }
  pd$ald_group <- as.character(pd$`disease status:ch1`)
  pd$ald_group[grepl("steatosis", pd$ald_group, ignore.case = TRUE)] <- "ALD_Steatosis"
  pd$ald_group[grepl("hepatitis", pd$ald_group, ignore.case = TRUE)] <- "ALD_AH"
  pd$ald_group[grepl("cirrhosis", pd$ald_group, ignore.case = TRUE)] <- "ALD_Cirrhosis"

  if (max(expr, na.rm = TRUE) > 100) expr <- log2(expr + 1)
  expr <- normalizeBetweenArrays(expr, method = "quantile")

  if (!file.exists(probe_map_file)) {
    stop("Missing probe map file: ", probe_map_file)
  }
  probe_map <- read.csv(probe_map_file, stringsAsFactors = FALSE)
  probe_map <- probe_map[probe_map$probe %in% rownames(expr), ]
  probe_map$mean_exp <- rowMeans(expr[probe_map$probe, , drop = FALSE], na.rm = TRUE)
  probe_map <- probe_map[order(probe_map$mean_exp, decreasing = TRUE), ]
  probe_map <- probe_map[!duplicated(probe_map$SYMBOL), ]

  expr_g <- expr[probe_map$probe, , drop = FALSE]
  rownames(expr_g) <- probe_map$SYMBOL

  list(expr = expr_g, pd = pd)
}

cat("-- Loading MASLD (GSE135251) --\n")
obj135 <- readRDS(file.path(out_dir, "GSE135251_MASLD_prepared.rds"))
expr135_raw <- as.matrix(obj135$expr)
pd135 <- obj135$pdata
pd135$group_bin <- ifelse(tolower(pd135$analysis_group) == "control", "Control", "MASLD")

if (max(expr135_raw, na.rm = TRUE) > 50) {
  expr135 <- logcpm_normalize(expr135_raw)
  cat("MASLD expression converted from counts to logCPM.\n")
} else {
  expr135 <- expr135_raw
  cat("MASLD expression already on log-like scale.\n")
}

keep135 <- pd135$group_bin %in% c("Control", "MASLD")
expr135 <- expr135[, keep135, drop = FALSE]
pd135 <- pd135[keep135, , drop = FALSE]
cat("MASLD dim:", dim(expr135)[1], "x", dim(expr135)[2], "\n")
cat("MASLD groups:\n")
print(table(pd135$group_bin))

cat("-- Loading ALD (GSE103580) --\n")
obj103 <- load_gse103580(out_dir)
expr103 <- as.matrix(obj103$expr)
pd103 <- obj103$pd
if (!("ald_group" %in% colnames(pd103)) && ("disease status:ch1" %in% colnames(pd103))) {
  pd103$ald_group <- as.character(pd103$`disease status:ch1`)
}
cat("ALD dim:", dim(expr103)[1], "x", dim(expr103)[2], "\n")
if ("ald_group" %in% colnames(pd103)) {
  cat("ALD groups:\n")
  print(table(pd103$ald_group))
}

common_genes <- intersect(rownames(expr135), rownames(expr103))
cat("Common genes:", length(common_genes), "\n")
if (length(common_genes) < 500) stop("Too few common genes for robust contrast")

expr135_c <- expr135[common_genes, , drop = FALSE]
expr103_c <- expr103[common_genes, , drop = FALSE]

# Per-gene within-dataset standardization to remove scale mismatch.
expr135_z <- zscore_rows(expr135_c)
expr103_z <- zscore_rows(expr103_c)

combined <- cbind(expr135_z, expr103_z)
disease <- c(as.character(pd135$group_bin), rep("ALD", ncol(expr103_z)))
batch <- c(rep("MASLD_RNAseq", ncol(expr135_z)), rep("ALD_Microarray", ncol(expr103_z)))

cat("Combined matrix:", dim(combined)[1], "x", dim(combined)[2], "\n")
cat("Disease composition:\n")
print(table(disease))

cat("-- ComBat batch correction --\n")
mod_mat <- model.matrix(~ factor(disease, levels = c("Control", "MASLD", "ALD")))
combat_expr <- tryCatch(
  ComBat(
    dat = combined,
    batch = as.factor(batch),
    mod = mod_mat,
    par.prior = TRUE,
    prior.plots = FALSE
  ),
  error = function(e) {
    cat("ComBat failed, fallback to pre-ComBat matrix:", e$message, "\n")
    combined
  }
)

cat("-- limma contrasts --\n")
dis_f <- factor(disease, levels = c("Control", "MASLD", "ALD"))
design <- model.matrix(~ 0 + dis_f)
colnames(design) <- c("Control", "MASLD", "ALD")
contr <- makeContrasts(
  MASLD_vs_Control = MASLD - Control,
  ALD_vs_Control = ALD - Control,
  MASLD_vs_ALD = MASLD - ALD,
  levels = design
)
fit <- lmFit(combat_expr, design)
fit <- contrasts.fit(fit, contr)
fit <- eBayes(fit)

get_tt <- function(coef_name) {
  tt <- topTable(fit, coef = coef_name, number = Inf, sort.by = "t")
  tt$gene <- rownames(tt)
  tt$sig <- !is.na(tt$adj.P.Val) & tt$adj.P.Val < 0.05 & abs(tt$logFC) >= log2(1.2)
  cat(
    coef_name, "DEGs:", sum(tt$sig),
    " up:", sum(tt$sig & tt$logFC > 0),
    " dn:", sum(tt$sig & tt$logFC < 0), "\n"
  )
  tt
}

tt_mc <- get_tt("MASLD_vs_Control")
tt_ac <- get_tt("ALD_vs_Control")
tt_ma <- get_tt("MASLD_vs_ALD")

cat("-- Loading module-level gene sets --\n")
wgcna <- readRDS(file.path(out_dir, "WGCNA_MASLD.rds"))
deg_res <- readRDS(file.path(out_dir, "DEG_results.rds"))
if (!("gene_colors" %in% names(wgcna))) stop("WGCNA_MASLD.rds missing gene_colors")
mod_colors <- wgcna$gene_colors

gene_sets <- list(
  Shared_DEGs = intersect(deg_res$shared, common_genes),
  MASLD_specific = intersect(deg_res$masld_only, common_genes),
  ALD_specific = intersect(deg_res$ald_only, common_genes)
)
for (mod in unique(mod_colors)) {
  g <- intersect(names(mod_colors)[mod_colors == mod], common_genes)
  if (length(g) >= 10) gene_sets[[paste0("MASLD_mod_", mod)]] <- g
}
cat("Gene sets loaded:", length(gene_sets), "\n")

cat("-- fgsea (MASLD vs ALD) --\n")
ranked <- tt_ma$t
names(ranked) <- tt_ma$gene
ranked <- ranked[!is.na(ranked)]
ranked <- sort(ranked, decreasing = TRUE)

valid_sets <- gene_sets[sapply(gene_sets, length) >= 10]
if (length(valid_sets) > 0) {
  fgsea_res <- fgsea(
    pathways = valid_sets,
    stats = ranked,
    minSize = 10,
    maxSize = 5000,
    nperm = 1000,
    nproc = 1
  )
  fgsea_df <- as.data.frame(fgsea_res)[order(fgsea_res$pval), c("pathway", "NES", "pval", "padj", "size")]
} else {
  fgsea_res <- data.frame()
  fgsea_df <- data.frame(pathway = character(0), NES = numeric(0), pval = numeric(0), padj = numeric(0), size = integer(0))
}
print(fgsea_df)

cat("-- Enrichment summary figure --\n")
if (nrow(fgsea_df) > 0) {
  fg_plot_df <- fgsea_df %>%
    mutate(
      set_class = case_when(
        pathway %in% c("Shared_DEGs", "MASLD_specific", "ALD_specific") ~ "DEG sets",
        grepl("^MASLD_mod_", pathway) ~ "MASLD modules",
        TRUE ~ "Other"
      ),
      pathway_label = gsub("^MASLD_mod_", "Module ", pathway),
      pathway_label = gsub("_", " ", pathway_label)
    )

  core_sets <- fg_plot_df %>% filter(set_class == "DEG sets")
  top_modules <- fg_plot_df %>%
    filter(set_class == "MASLD modules") %>%
    arrange(padj, desc(abs(NES))) %>%
    slice_head(n = 8)

  plot_df <- bind_rows(core_sets, top_modules) %>%
    distinct(pathway, .keep_all = TRUE) %>%
    filter(is.finite(NES), !is.na(padj))

  if (nrow(plot_df) > 0) {
    plot_df <- plot_df %>%
      mutate(
        direction = ifelse(NES >= 0, "MASLD-enriched", "ALD-enriched"),
        stat_label = paste0(
          "NES=", sprintf("%.2f", NES),
          "; FDR=", formatC(padj, format = "e", digits = 2)
        )
      ) %>%
      arrange(NES)

    plot_df$pathway_label <- factor(plot_df$pathway_label, levels = plot_df$pathway_label)
    x_span <- max(abs(plot_df$NES), na.rm = TRUE)
    x_pad <- max(0.2, 0.16 * x_span)

    p_enrich <- ggplot(plot_df, aes(x = NES, y = pathway_label, fill = direction)) +
      geom_col(width = 0.68, alpha = 0.92) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.5) +
      geom_text(
        aes(label = stat_label, hjust = ifelse(NES >= 0, -0.04, 1.04)),
        size = 3
      ) +
      scale_fill_manual(values = c(
        "MASLD-enriched" = "#2166AC",
        "ALD-enriched" = "#D6604D"
      )) +
      scale_x_continuous(limits = c(-x_span - x_pad, x_span + x_pad)) +
      coord_cartesian(clip = "off") +
      labs(
        title = "Direct-contrast enrichment profile (MASLD vs ALD)",
        subtitle = "Positive NES indicates MASLD enrichment; negative NES indicates ALD enrichment",
        x = "Normalized enrichment score (NES)",
        y = NULL,
        fill = NULL
      ) +
      theme_classic(base_size = 11) +
      theme(
        legend.position = "top",
        plot.margin = margin(5.5, 130, 5.5, 5.5)
      )

    ggsave(
      file.path(fig_dir, "Fig_DirectContrast_Enrichment.pdf"),
      p_enrich,
      width = 10,
      height = 6.2
    )
    cat("Saved: Fig_DirectContrast_Enrichment.pdf\n")
  }
}

cat("-- KEGG GSEA (optional) --\n")
kegg_gsea <- NULL
kegg_df <- data.frame()
eg <- suppressMessages(
  bitr(
    names(ranked),
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db,
    drop = TRUE
  )
)
if (!is.null(eg) && nrow(eg) > 0) {
  gl <- ranked[eg$SYMBOL]
  names(gl) <- eg$ENTREZID
  gl <- sort(gl, decreasing = TRUE)
  kegg_gsea <- tryCatch(
    suppressMessages(
      gseKEGG(
        geneList = gl,
        organism = "hsa",
        minGSSize = 15,
        maxGSSize = 500,
        pvalueCutoff = 0.2,
        pAdjustMethod = "BH",
        eps = 0,
        seed = TRUE
      )
    ),
    error = function(e) {
      cat("KEGG GSEA failed:", e$message, "\n")
      NULL
    }
  )
  if (!is.null(kegg_gsea) && nrow(kegg_gsea) > 0) {
    kegg_df <- as.data.frame(kegg_gsea)[, c("Description", "NES", "pvalue", "p.adjust", "setSize")]
    write.csv(kegg_df, file.path(tab_dir, "KEGG_GSEA_MASLD_vs_ALD.csv"), row.names = FALSE)
  }
}

cat("-- Module projection sanity check --\n")
for (nm in names(valid_sets)) {
  g <- intersect(valid_sets[[nm]], tt_ma$gene)
  if (length(g) < 5) next
  m <- mean(tt_ma$logFC[match(g, tt_ma$gene)], na.rm = TRUE)
  cat(sprintf("  %-28s n=%4d meanLogFC=%+.3f\n", nm, length(g), m))
}

cat("-- Volcano plot --\n")
top_up <- head(tt_ma$gene[!is.na(tt_ma$adj.P.Val) & tt_ma$adj.P.Val < 0.01 & tt_ma$logFC > 0], 10)
top_dn <- head(tt_ma$gene[!is.na(tt_ma$adj.P.Val) & tt_ma$adj.P.Val < 0.01 & tt_ma$logFC < 0], 10)

plot_df <- tt_ma %>%
  filter(!is.na(adj.P.Val), !is.na(logFC)) %>%
  mutate(
    neg_log10 = pmin(-log10(adj.P.Val + 1e-300), 50),
    color = case_when(
      sig & logFC > 0 ~ "Higher in MASLD",
      sig & logFC < 0 ~ "Higher in ALD",
      TRUE ~ "NS"
    ),
    label = ifelse(gene %in% c(top_up, top_dn), gene, NA_character_)
  )

p_v <- ggplot(plot_df, aes(logFC, neg_log10, color = color, label = label)) +
  geom_point(alpha = 0.4, size = 0.7) +
  geom_text_repel(size = 2.4, max.overlaps = 12, na.rm = TRUE, show.legend = FALSE) +
  scale_color_manual(
    values = c(
      "Higher in MASLD" = "#2166AC",
      "Higher in ALD" = "#D6604D",
      "NS" = "grey70"
    )
  ) +
  geom_vline(xintercept = c(-log2(1.2), log2(1.2)), linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.4) +
  labs(
    title = "Direct contrast: MASLD vs ALD (scaled + ComBat)",
    subtitle = "Positive logFC = higher in MASLD",
    x = "log2 FC (MASLD / ALD)",
    y = "-log10 FDR",
    color = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "top")
ggsave(file.path(fig_dir, "Fig_DirectContrast_Volcano.pdf"), p_v, width = 7, height = 6)

qc_df <- data.frame(
  metric = c(
    "common_genes",
    "max_abs_logFC_MASLD_vs_ALD",
    "median_abs_logFC_MASLD_vs_ALD",
    "n_sig_MASLD_vs_ALD"
  ),
  value = c(
    length(common_genes),
    max(abs(tt_ma$logFC), na.rm = TRUE),
    median(abs(tt_ma$logFC), na.rm = TRUE),
    sum(tt_ma$sig, na.rm = TRUE)
  )
)

saveRDS(
  list(
    tt_mc = tt_mc,
    tt_ac = tt_ac,
    tt_ma = tt_ma,
    fgsea_res = fgsea_res,
    kegg_gsea = kegg_gsea,
    qc = qc_df
  ),
  file.path(out_dir, "DirectContrast_results.rds")
)

write.csv(tt_ma, file.path(tab_dir, "DirectContrast_MASLD_vs_ALD.csv"), row.names = FALSE)
write.csv(tt_mc, file.path(tab_dir, "DirectContrast_MASLD_vs_Control.csv"), row.names = FALSE)
write.csv(tt_ac, file.path(tab_dir, "DirectContrast_ALD_vs_Control.csv"), row.names = FALSE)
write.csv(fgsea_df, file.path(tab_dir, "fgsea_module_MASLD_vs_ALD.csv"), row.names = FALSE)
write.csv(qc_df, file.path(tab_dir, "direct_contrast_qc.csv"), row.names = FALSE)

cat("\nScript 11 complete.\n")
