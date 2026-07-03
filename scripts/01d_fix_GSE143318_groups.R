library(dplyr)
out_dir <- "MASLD_ALD/output/data"

obj <- readRDS(file.path(out_dir, "GSE143318_processed.rds"))
expr <- obj$expr

# Remove ENTREZID column if present
sample_cols <- colnames(expr)[grepl("^(N|AC|AH)", colnames(expr))]
expr_clean <- expr[, sample_cols]

# Create pData
pd_new <- data.frame(
  sample_id = sample_cols,
  group = ifelse(grepl("^N",  sample_cols), "Control",
          ifelse(grepl("^AC", sample_cols), "ALD_Cirrhosis", "ALD_AH")),
  stringsAsFactors = FALSE
)

cat("Groups:\n"); print(table(pd_new$group))
cat("Dim:", dim(expr_clean), "\n")

obj$expr  <- expr_clean
obj$pdata <- pd_new
saveRDS(obj, file.path(out_dir, "GSE143318_processed.rds"))
write.csv(pd_new, file.path(out_dir, "GSE143318_pdata.csv"), row.names=FALSE)
cat("Done\n")
