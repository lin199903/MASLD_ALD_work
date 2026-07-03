##############################################################
# MASLD–ALD Shared/Specific Module Study
# Script 01: Download ALD GEO datasets
#
# Datasets:
#   GSE28619  �?AH (alcoholic hepatitis) vs control, microarray GPL10558
#   GSE143318 �?AH + alcoholic cirrhosis + donor, RNA-seq
#   GSE167308 �?Multi-stage ALD (healthy/steatosis/AH/ASC), RNA-seq
#   GSE103580 �?Multi-stage ALD (HC/steatosis/SAH/ASH), microarray
##############################################################


if (!requireNamespace("GEOquery", quietly = TRUE)) BiocManager::install("GEOquery")
if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")

library(GEOquery)
library(data.table)
library(dplyr)

options(timeout = 600)   # 10 min for large downloads

out_dir <- "MASLD_ALD/output/data"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ════════════════════════════════════════════════════════════
# Helper: download, extract expression matrix + pdata
# ════════════════════════════════════════════════════════════
download_geo <- function(gse_id, destdir = out_dir) {
  cat("\n══ Downloading", gse_id, "══\n")
  gset <- tryCatch(
    getGEO(gse_id, destdir = destdir, AnnotGPL = TRUE, getGPL = TRUE),
    error = function(e) { message("ERROR: ", e$message); return(NULL) }
  )
  if (is.null(gset)) return(NULL)
  if (is.list(gset)) gset <- gset[[1]]

  # pData
  pd <- pData(gset)
  write.csv(pd, file.path(destdir, paste0(gse_id, "_pdata_raw.csv")), row.names = TRUE)

  # Expression matrix
  expr <- exprs(gset)
  cat("  Expression dim:", dim(expr), "\n")

  # Feature data (for gene symbol mapping)
  fd <- fData(gset)
  write.csv(fd[, 1:min(6,ncol(fd))], file.path(destdir, paste0(gse_id, "_fdata.csv")))

  cat("  Samples:", ncol(expr), "\n")
  cat("  Group summary:\n")
  grp_col <- grep("group|disease|status|condition|tissue|diagnosis",
                  tolower(names(pd)), value = TRUE)[1]
  if (!is.na(grp_col)) print(table(pd[[grp_col]]))

  list(expr = expr, pdata = pd, fdata = fd, gse_id = gse_id)
}

# ════════════════════════════════════════════════════════════
# 1. GSE28619: AH vs Normal (Affymetrix HuGene-1_0-st-v1)
#    15 AH + 7 normal liver
# ════════════════════════════════════════════════════════════
gse28619 <- download_geo("GSE28619")
if (!is.null(gse28619)) {
  saveRDS(gse28619, file.path(out_dir, "GSE28619_raw.rds"))
  cat("�?GSE28619 saved\n")
}

# ════════════════════════════════════════════════════════════
# 2. GSE143318: AH + AC + Donor liver (RNA-seq counts)
#    Multiple disease severity groups
# ════════════════════════════════════════════════════════════
gse143318 <- download_geo("GSE143318")
if (!is.null(gse143318)) {
  saveRDS(gse143318, file.path(out_dir, "GSE143318_raw.rds"))
  cat("�?GSE143318 saved\n")
}

# ════════════════════════════════════════════════════════════
# 3. GSE167308: healthy/steatosis/AH/ASC RNA-seq
# ════════════════════════════════════════════════════════════
gse167308 <- download_geo("GSE167308")
if (!is.null(gse167308)) {
  saveRDS(gse167308, file.path(out_dir, "GSE167308_raw.rds"))
  cat("�?GSE167308 saved\n")
}

# ════════════════════════════════════════════════════════════
# 4. GSE103580: HC/steatosis/SAH/ASH multi-stage ALD microarray
# ════════════════════════════════════════════════════════════
gse103580 <- download_geo("GSE103580")
if (!is.null(gse103580)) {
  saveRDS(gse103580, file.path(out_dir, "GSE103580_raw.rds"))
  cat("�?GSE103580 saved\n")
}

cat("\n\n�?All ALD downloads attempted. Check", out_dir, "\n")
