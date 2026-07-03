##############################################################
# Fix GSE143318 processing
# Count file has annotation columns + sample columns
##############################################################

library(dplyr)
library(GEOquery)

out_dir <- "MASLD_ALD/output/data"

# Read raw counts with proper header
count_file <- "MASLD_ALD/output/data/GSE143318/GSE143318_Rawcount.txt.gz"
cat("Reading count file...\n")
raw <- read.table(gzfile(count_file), header=TRUE, sep="\t",
                  stringsAsFactors=FALSE, check.names=FALSE)
cat("Raw dims:", dim(raw), "\n")
cat("First 6 columns:", paste(names(raw)[1:6], collapse=", "), "\n")
cat("All columns:\n"); print(names(raw))
cat("First 3 rows:\n"); print(raw[1:3, 1:8])

# Identify annotation columns vs count columns
# Count columns are typically numeric (N1, N2, AH1, etc.)
annot_cols <- c("ENSEMBL","SYMBOL","ENTREZID","Gene","gene_id","gene_name",
                "gene_biotype","gene_type","length")
sample_cols <- names(raw)[!names(raw) %in% annot_cols &
                           !names(raw) %in% c("","NA") &
                           apply(raw, 2, function(x) !all(is.na(suppressWarnings(as.numeric(x[!is.na(x)])))))]

# Better: identify columns with integer-like values (counts)
is_count_col <- sapply(names(raw), function(col) {
  vals <- raw[[col]]
  num_vals <- suppressWarnings(as.numeric(as.character(vals)))
  sum(!is.na(num_vals)) > nrow(raw) * 0.8  # >80% numeric
})
count_cols <- names(raw)[is_count_col]
cat("\nCount columns:", paste(count_cols, collapse=", "), "\n")

# Gene name column
symbol_col <- names(raw)[names(raw) %in% c("SYMBOL","symbol","Gene.Symbol","gene_name","HGNC")][1]
if (is.na(symbol_col)) symbol_col <- "SYMBOL"  # fallback

# Try to get gene symbols
if (symbol_col %in% names(raw)) {
  genes <- raw[[symbol_col]]
} else if ("ENSEMBL" %in% names(raw)) {
  # Map Ensembl to symbol
  genes <- raw[["ENSEMBL"]]
  if ("ENTREZID" %in% names(raw)) genes <- raw[["ENTREZID"]]
}

# Build count matrix
count_mat <- raw[, count_cols, drop=FALSE]
count_mat <- apply(count_mat, 2, as.numeric)
cat("Count matrix dims:", dim(count_mat), "\n")

# Filter to genes with valid symbols
valid_gene_mask <- !is.na(genes) & genes != "" & genes != "NA"
count_mat <- count_mat[valid_gene_mask, ]
genes <- genes[valid_gene_mask]
cat("After filtering NA genes:", nrow(count_mat), "\n")

# Deduplicate by summing counts
count_df <- as.data.frame(count_mat)
count_df$gene <- genes
count_agg <- count_df %>%
  group_by(gene) %>%
  summarise(across(everything(), sum, .names="{.col}"), .groups="drop")

count_final <- as.matrix(count_agg[, -1])
rownames(count_final) <- count_agg$gene
cat("Final count matrix dims:", dim(count_final), "\n")
cat("Column names:", paste(colnames(count_final), collapse=", "), "\n")

# Get pData from GEO
gset_list <- getGEO("GSE143318", destdir = out_dir,
                    AnnotGPL = FALSE, getGPL = FALSE)
gset <- if (is.list(gset_list)) gset_list[[1]] else gset_list
pd <- pData(gset)

cat("\npData columns:\n"); print(names(pd))
char_cols <- grep("ch1$|disease|condition|group|source_name",
                  names(pd), ignore.case=TRUE, value=TRUE)
for(col in char_cols[1:min(5,length(char_cols))]) {
  cat(col, ":", paste(pd[[col]][1:4], collapse=" | "), "\n")
}

# Identify disease group column
grp_col <- char_cols[length(char_cols)]
pd <- pd %>%
  mutate(
    group = case_when(
      grepl("normal|control|healthy|donor|N\\d",
            .data[[grp_col]], ignore.case=TRUE) ~ "Control",
      grepl("hepatitis|AH|SAH|alcoholic.hepat",
            .data[[grp_col]], ignore.case=TRUE) ~ "ALD_AH",
      grepl("cirrhosis|AC|fibrosis",
            .data[[grp_col]], ignore.case=TRUE) ~ "ALD_Cirrhosis",
      grepl("steatosis|fatty",
            .data[[grp_col]], ignore.case=TRUE) ~ "ALD_Steatosis",
      TRUE ~ as.character(.data[[grp_col]])
    )
  )
cat("\nGroup distribution:\n"); print(table(pd$group))

# Match sample IDs between counts and pData
# pData geo_accession like GSM1234567
# Count columns might be N1, N2, AH1, etc.
# Try to match via sample description
cat("Count colnames:", paste(colnames(count_final), collapse=", "), "\n")
cat("pData titles:", paste(pd$title[1:5], collapse=", "), "\n")

# Log-transform counts
log_counts <- log2(count_final + 1)

# Save
saveRDS(list(
  expr   = log_counts,
  pdata  = pd,
  gse_id = "GSE143318",
  count_colnames = colnames(count_final)
), file.path(out_dir, "GSE143318_processed.rds"))

write.csv(pd, file.path(out_dir, "GSE143318_pdata.csv"), row.names=FALSE)
cat("\nâœ?GSE143318 processed\n")
cat("  Genes:", nrow(log_counts), "\n")
cat("  Samples:", ncol(log_counts), "\n")
