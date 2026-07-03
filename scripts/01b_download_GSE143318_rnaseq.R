##############################################################
# Download GSE143318 RNA-seq counts from GEO supplementary files
# This dataset stores counts in GSE143318_raw_counts.txt.gz
##############################################################

library(GEOquery)
library(dplyr)

out_dir <- "MASLD_ALD/output/data"

cat("Downloading GSE143318 metadata...\n")
gset_list <- getGEO("GSE143318", destdir = out_dir,
                    AnnotGPL = FALSE, getGPL = FALSE)
gset <- if (is.list(gset_list)) gset_list[[1]] else gset_list

pd <- pData(gset)
cat("pData columns:\n"); print(names(pd))

# Check characteristics
char_cols <- grep("characteristics", names(pd), value=TRUE)
for(col in char_cols) {
  cat(col, ":", paste(pd[[col]][1:3], collapse=" | "), "\n")
}

# Download supplementary count file
supp_url <- getGEOSuppFiles("GSE143318", makeDirectory = FALSE,
                             baseDir = out_dir, fetch_files = FALSE)
cat("Supplementary files:\n"); print(supp_url)

# Download the counts file
getGEOSuppFiles("GSE143318", makeDirectory = TRUE, baseDir = out_dir)

# After download, look for count file
supp_files <- list.files(file.path(out_dir, "GSE143318"), full.names=TRUE)
cat("Downloaded files:\n"); print(supp_files)

# Find and load count file
count_file <- supp_files[grep("count|matrix|expr", basename(supp_files), ignore.case=TRUE)][1]
if (!is.na(count_file)) {
  if (grepl("\\.gz$", count_file)) {
    counts <- read.table(gzfile(count_file), header=TRUE, row.names=1, sep="\t")
  } else {
    counts <- read.table(count_file, header=TRUE, row.names=1, sep="\t")
  }
  cat("Count matrix dims:", dim(counts), "\n")

  # Map sample IDs from counts to pData
  pd$sample_title <- gsub(" ", "_", pd$title)
  cat("Sample titles in pData:\n", paste(pd$title[1:5], collapse="\n"), "\n")
  cat("Column names in counts:\n", paste(colnames(counts)[1:5], collapse="\n"), "\n")

  # Save
  saveRDS(list(
    expr   = as.matrix(counts),
    pdata  = pd,
    fdata  = data.frame(row.names=rownames(counts)),
    gse_id = "GSE143318"
  ), file.path(out_dir, "GSE143318_raw.rds"))

  write.csv(pd, file.path(out_dir, "GSE143318_pdata_raw.csv"))
  cat("âœ?GSE143318 saved\n")
} else {
  cat("No count file found. Check:", out_dir, "/GSE143318/\n")
}
