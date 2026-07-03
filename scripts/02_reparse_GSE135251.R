##############################################################
# MASLD–ALD Study
# Script 02: Re-parse GSE135251 with full clinical metadata
#            (NAS score, fibrosis stage, paper groups)
##############################################################


library(GEOquery)
library(dplyr)
library(data.table)

out_dir <- "MASLD_ALD/output/data"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load existing expression matrix (already processed) ──
cat("Loading existing GSE135251 expression matrix...\n")
expr_masld <- read.csv(
  "step1/1.3.2_Meta_GSE135251/data/GSE135251_expression_matrix.csv",
  row.names = 1, check.names = FALSE
)
cat("Expression dim:", dim(expr_masld), "\n")

# ── 2. Re-parse series matrix for detailed metadata ──────────
cat("Parsing series matrix for clinical metadata...\n")
gset_list <- getGEO("GSE135251",
                     destdir = ".",
                     AnnotGPL = FALSE,
                     getGPL  = FALSE)
gset <- if (is.list(gset_list)) gset_list[[1]] else gset_list

pd_raw <- pData(gset)
cat("pData columns:\n")
print(names(pd_raw))

# ── 3. Extract key clinical variables ───────────────────────
# GEOquery parses characteristics into direct column names
cat("\nAll pData columns:\n"); print(names(pd_raw))

# Direct column access �?confirmed column names from output
pd_clean <- pd_raw %>%
  mutate(
    nas_score      = as.numeric(`nas score:ch1`),
    fibrosis_stage = as.numeric(`fibrosis stage:ch1`),
    paper_group    = trimws(`group in paper:ch1`),
    disease        = trimws(`disease:ch1`),
    stage          = trimws(`Stage:ch1`)
  ) %>%
  select(geo_accession, title, nas_score, fibrosis_stage,
         paper_group, disease, stage)

# Assign our analysis groups
pd_clean <- pd_clean %>%
  mutate(
    analysis_group = case_when(
      paper_group == "Control"    ~ "Control",
      paper_group == "NAFL"       ~ "MASLD_NAFL",     # steatosis only
      grepl("F0|F1", paper_group) ~ "MASLD_F0F1",     # early NASH
      grepl("F2",    paper_group) ~ "MASLD_F2",       # moderate fibrosis
      grepl("F3",    paper_group) ~ "MASLD_F3",       # advanced fibrosis
      grepl("F4",    paper_group) ~ "MASLD_F4",       # cirrhosis
      TRUE ~ paper_group
    ),
    # Binary grouping for DEG
    masld_binary = ifelse(paper_group == "Control", "Control", "MASLD")
  )

cat("\nAnalysis group distribution:\n")
print(table(pd_clean$analysis_group))

cat("\nFibrosis stage distribution:\n")
print(table(pd_clean$fibrosis_stage, useNA = "always"))

# Match sample IDs between expression matrix and pdata
# Expression matrix sample IDs are like "GSE135251_GSM3998167"
# pData uses "GSM3998167"
pd_clean$sample_id_expr <- paste0("GSE135251_", pd_clean$geo_accession)
matched <- pd_clean$sample_id_expr %in% colnames(expr_masld)
cat("\nMatched samples:", sum(matched), "/", nrow(pd_clean), "\n")

pd_final <- pd_clean[matched, ]

# ── 4. Save outputs ──────────────────────────────────────────
write.csv(pd_final, file.path(out_dir, "GSE135251_pdata_detailed.csv"),
          row.names = FALSE)

# Save expression matrix subset (matched samples only)
expr_sub <- expr_masld[, pd_final$sample_id_expr]
write.csv(expr_sub, file.path(out_dir, "GSE135251_expression_forALD.csv"))

saveRDS(list(expr = expr_sub, pdata = pd_final),
        file.path(out_dir, "GSE135251_MASLD_prepared.rds"))

cat("�?GSE135251 re-parsed and saved\n")
cat("  Expression:", dim(expr_sub), "\n")
cat("  pData rows:", nrow(pd_final), "\n")
