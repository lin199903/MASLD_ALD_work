##############################################################
# MASLD-ALD Study
# Script 14: Download core scRNA/ST datasets
#
# Core targets:
# - GSE202379 (snRNA-seq): Seurat object + series matrix
# - GSE278662 (Visium ST): core h5/matrix/spatial files + series matrix
##############################################################

ROOT_DIR <- "."
PROJ_DIR <- "MASLD_ALD"
OUT_DIR <- file.path(PROJ_DIR, "output", "data", "scst_core")
DIR_202379 <- file.path(OUT_DIR, "GSE202379")
DIR_278662 <- file.path(OUT_DIR, "GSE278662")

dir.create(DIR_202379, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_278662, recursive = TRUE, showWarnings = FALSE)

cat("=== Script 14: Download core scRNA/ST datasets ===\n")
cat("Output root:", OUT_DIR, "\n\n")

download_if_missing <- function(url, destfile, mode = "wb", timeout = 7200) {
  if (file.exists(destfile) && file.info(destfile)$size > 0) {
    cat("  [skip] exists:", basename(destfile), "\n")
    return(invisible(TRUE))
  }
  cat("  [get ]", basename(destfile), "\n")
  old_timeout <- getOption("timeout")
  options(timeout = timeout)
  on.exit(options(timeout = old_timeout), add = TRUE)
  tryCatch(
    {
      utils::download.file(url = url, destfile = destfile, mode = mode, quiet = FALSE)
      TRUE
    },
    error = function(e) {
      cat("  [fail]", basename(destfile), ":", conditionMessage(e), "\n")
      FALSE
    }
  )
}

parse_ftp_links <- function(index_url) {
  txt <- tryCatch(readLines(index_url, warn = FALSE), error = function(e) character(0))
  if (length(txt) == 0) return(character(0))
  href <- regmatches(txt, gregexpr('href="[^"]+"', txt))
  href <- gsub('href="|"$', "", unlist(href))
  href <- href[!grepl("^/|^https?://|^\\?$", href)]
  unique(href)
}

# ---------------- GSE202379 ----------------
cat("\n[1/2] GSE202379\n")
base_202379_suppl <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202379/suppl/"
base_202379_matrix <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202379/matrix/"

files_202379 <- c(
  "GSE202379_SeuratObject_AllCells.rds.gz",
  "GSE202379_RAW.tar"
)
for (f in files_202379) {
  download_if_missing(
    url = paste0(base_202379_suppl, f),
    destfile = file.path(DIR_202379, f)
  )
}
download_if_missing(
  url = paste0(base_202379_matrix, "GSE202379_series_matrix.txt.gz"),
  destfile = file.path(DIR_202379, "GSE202379_series_matrix.txt.gz")
)

# ---------------- GSE278662 ----------------
cat("\n[2/2] GSE278662\n")
base_278662_suppl <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278662/suppl/"
base_278662_matrix <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278662/matrix/"

links_278662 <- parse_ftp_links(base_278662_suppl)
if (length(links_278662) == 0) {
  cat("  [warn] no links parsed from GSE278662 supplementary index\n")
} else {
  keep_pattern <- paste(
    c(
      "_raw_feature_bc_matrix\\.h5\\.gz$",
      "_matrix\\.mtx\\.gz$",
      "_barcodes\\.tsv\\.gz$",
      "_features\\.tsv\\.gz$",
      "_tissue_positions\\.csv\\.gz$",
      "_scalefactors_json\\.json\\.gz$",
      "_spatial_enrichment\\.csv\\.gz$",
      "_tissue_lowres_image\\.png\\.gz$"
    ),
    collapse = "|"
  )
  keep_278662 <- links_278662[grepl(keep_pattern, links_278662)]
  cat("  selected files:", length(keep_278662), "\n")
  for (f in keep_278662) {
    download_if_missing(
      url = paste0(base_278662_suppl, f),
      destfile = file.path(DIR_278662, f)
    )
  }
}

download_if_missing(
  url = paste0(base_278662_matrix, "GSE278662_series_matrix.txt.gz"),
  destfile = file.path(DIR_278662, "GSE278662_series_matrix.txt.gz")
)

# ---------------- Manifest ----------------
manifest <- data.frame(
  path = character(0),
  size_bytes = numeric(0),
  mtime = character(0),
  stringsAsFactors = FALSE
)

collect_manifest <- function(dir_path) {
  files <- list.files(dir_path, full.names = TRUE, recursive = TRUE)
  if (length(files) == 0) return(NULL)
  info <- file.info(files)
  data.frame(
    path = normalizePath(files, winslash = "/", mustWork = FALSE),
    size_bytes = info$size,
    mtime = as.character(info$mtime),
    stringsAsFactors = FALSE
  )
}

manifest <- rbind(manifest, collect_manifest(DIR_202379), collect_manifest(DIR_278662))
manifest <- manifest[!is.na(manifest$size_bytes), , drop = FALSE]

manifest_csv <- file.path(OUT_DIR, "core_download_manifest.csv")
write.csv(manifest, manifest_csv, row.names = FALSE)

cat("\nSaved manifest:", manifest_csv, "\n")
cat("GSE202379 files:", nrow(subset(manifest, grepl("GSE202379", path, fixed = TRUE))), "\n")
cat("GSE278662 files:", nrow(subset(manifest, grepl("GSE278662", path, fixed = TRUE))), "\n")
cat("\n=== Script 14 complete ===\n")
