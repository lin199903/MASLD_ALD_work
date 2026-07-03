##############################################################
# MASLD–ALD Study
# Script 03: Process ALD GEO datasets
#            Normalize, map gene symbols, filter samples
##############################################################


library(GEOquery)
library(limma)
library(dplyr)
library(data.table)

if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) BiocManager::install("org.Hs.eg.db")
library(org.Hs.eg.db)
library(AnnotationDbi)

out_dir <- "MASLD_ALD/output/data"

# ════════════════════════════════════════════════════════════
# Helper: gene symbol mapping
# ════════════════════════════════════════════════════════════
map_to_symbol <- function(expr, fdata) {
  # Find gene symbol column in fdata
  sym_col <- grep("symbol|gene.symbol|gene_symbol|GENE_SYMBOL",
                  names(fdata), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(sym_col)) {
    # Try Entrez mapping
    eid_col <- grep("entrez|gene_id|GENE_ID",
                    names(fdata), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(eid_col)) {
      map <- AnnotationDbi::select(org.Hs.eg.db,
                                   keys = as.character(fdata[[eid_col]]),
                                   columns = "SYMBOL", keytype = "ENTREZID")
      fdata$SYMBOL <- map$SYMBOL[match(fdata[[eid_col]], map$ENTREZID)]
      sym_col <- "SYMBOL"
    } else {
      stop("Cannot find gene symbol or Entrez ID column in fdata")
    }
  }
  genes <- fdata[[sym_col]]
  genes <- gsub("[[:space:]]", "", genes)
  keep  <- !is.na(genes) & genes != "" & !duplicated(genes)
  expr_out <- expr[keep, ]
  rownames(expr_out) <- genes[keep]
  cat("  Genes after symbol mapping:", nrow(expr_out), "\n")
  expr_out
}

# ════════════════════════════════════════════════════════════
# 1. Process GSE28619 (AH microarray, GPL10558)
# ════════════════════════════════════════════════════════════
cat("══ Processing GSE28619 ══\n")
obj28619 <- readRDS(file.path(out_dir, "GSE28619_raw.rds"))

expr_28619 <- obj28619$expr
pd_28619   <- obj28619$pdata
fd_28619   <- obj28619$fdata

cat("Raw dims:", dim(expr_28619), "\n")
cat("pData columns:\n"); print(names(pd_28619))

# Identify group column �?prefer disease-specific columns over generic "status"
grp_candidates <- grep("disease|condition|sample.group|tissue|ch1",
                       names(pd_28619), ignore.case = TRUE, value = TRUE)
grp_candidates <- grp_candidates[!grepl("^status$|platform|protocol|source_name|organism|extract|label|taxid|molecule",
                                         grp_candidates, ignore.case = TRUE)]
grp_col <- grp_candidates[length(grp_candidates)]  # last ch1 column most specific
cat("Group column:", grp_col, "\n")
print(table(pd_28619[[grp_col]]))

# Recode groups
pd_28619 <- pd_28619 %>%
  mutate(
    group = case_when(
      grepl("normal|control|healthy|donor",
            .data[[grp_col]], ignore.case = TRUE) ~ "Control",
      grepl("alcohol|AH|hepatitis|SAH|ASH",
            .data[[grp_col]], ignore.case = TRUE) ~ "ALD_AH",
      grepl("cirrhosis|cirrhotic|AC",
            .data[[grp_col]], ignore.case = TRUE) ~ "ALD_Cirrhosis",
      TRUE ~ as.character(.data[[grp_col]])
    )
  )
cat("\nRecoded groups:\n"); print(table(pd_28619$group))

# Normalize (microarray: already log-normalized by GEO, verify)
expr_range <- range(expr_28619, na.rm = TRUE)
cat("Expression range:", expr_range, "\n")
if (expr_range[2] > 30) {
  cat("Log-transforming...\n")
  expr_28619 <- log2(expr_28619 + 1)
}

# Quantile normalize
expr_28619 <- normalizeBetweenArrays(expr_28619, method = "quantile")

# Map gene symbols
cat("fdata columns:", paste(names(fd_28619)[1:8], collapse=", "), "\n")
expr_28619_sym <- tryCatch(
  map_to_symbol(expr_28619, fd_28619),
  error = function(e) { cat("Symbol mapping error:", e$message, "\n"); NULL }
)
if (is.null(expr_28619_sym)) {
  # Fallback: use row names as-is
  expr_28619_sym <- expr_28619
}

# Save
saveRDS(list(expr = expr_28619_sym, pdata = pd_28619, gse_id = "GSE28619"),
        file.path(out_dir, "GSE28619_processed.rds"))
write.csv(data.frame(t(expr_28619_sym)),
          file.path(out_dir, "GSE28619_expression.csv"))
write.csv(pd_28619, file.path(out_dir, "GSE28619_pdata.csv"))
cat("�?GSE28619 processed\n")

# ════════════════════════════════════════════════════════════
# 2. Process GSE143318 (AH + AC + Donor, RNA-seq)
# ════════════════════════════════════════════════════════════
if (file.exists(file.path(out_dir, "GSE143318_raw.rds"))) {
  cat("\n══ Processing GSE143318 ══\n")
  obj143318 <- readRDS(file.path(out_dir, "GSE143318_raw.rds"))
  expr_143318 <- obj143318$expr
  pd_143318   <- obj143318$pdata
  fd_143318   <- obj143318$fdata

  cat("Raw dims:", dim(expr_143318), "\n")
  grp_col2 <- grep("disease|condition|group|status|source",
                   names(pd_143318), ignore.case = TRUE, value = TRUE)[1]
  print(table(pd_143318[[grp_col2]]))

  pd_143318 <- pd_143318 %>%
    mutate(
      group = case_when(
        grepl("normal|control|healthy|donor",
              .data[[grp_col2]], ignore.case = TRUE) ~ "Control",
        grepl("alcohol.hepatitis|AH|SAH",
              .data[[grp_col2]], ignore.case = TRUE) ~ "ALD_AH",
        grepl("cirrhosis|cirrhotic|AC",
              .data[[grp_col2]], ignore.case = TRUE) ~ "ALD_Cirrhosis",
        grepl("steatosis|fatty",
              .data[[grp_col2]], ignore.case = TRUE) ~ "ALD_Steatosis",
        TRUE ~ as.character(.data[[grp_col2]])
      )
    )
  cat("Recoded:\n"); print(table(pd_143318$group))

  # RNA-seq: normalize if needed
  if (max(expr_143318, na.rm = TRUE) > 100) {
    expr_143318 <- log2(expr_143318 + 1)
  }

  expr_143318_sym <- tryCatch(
    map_to_symbol(expr_143318, fd_143318),
    error = function(e) { cat("Error:", e$message, "\n"); expr_143318 }
  )

  saveRDS(list(expr = expr_143318_sym, pdata = pd_143318, gse_id = "GSE143318"),
          file.path(out_dir, "GSE143318_processed.rds"))
  write.csv(pd_143318, file.path(out_dir, "GSE143318_pdata.csv"))
  cat("�?GSE143318 processed\n")
} else {
  cat("GSE143318 not yet downloaded, skipping\n")
}

# ════════════════════════════════════════════════════════════
# 3. Process GSE167308 (multi-stage ALD RNA-seq) �?if available
# ════════════════════════════════════════════════════════════
for (gse_id in c("GSE167308", "GSE103580")) {
  rds_path <- file.path(out_dir, paste0(gse_id, "_raw.rds"))
  if (!file.exists(rds_path)) {
    cat(gse_id, "not yet downloaded, skipping\n"); next
  }
  cat("\n══ Processing", gse_id, "══\n")
  obj <- readRDS(rds_path)
  expr <- obj$expr
  pd   <- obj$pdata
  fd   <- obj$fdata

  cat("Dims:", dim(expr), "\n")
  if (max(expr, na.rm = TRUE) > 100) expr <- log2(expr + 1)
  if (!inherits(expr, "matrix")) {
    cat("Expression is not matrix; skipping\n"); next
  }
  expr_sym <- tryCatch(map_to_symbol(expr, fd),
                       error = function(e) { cat("Error:", e$message, "\n"); expr })
  saveRDS(list(expr = expr_sym, pdata = pd, gse_id = gse_id),
          file.path(out_dir, paste0(gse_id, "_processed.rds")))
  cat("�?, gse_id, "processed\n")
}

cat("\n\n�?Script 03 complete.\n")
