suppressPackageStartupMessages(library(pleioh2g))

cat("=== Cal_rg_h2g_jk_alltraits ===\n")
print(args(Cal_rg_h2g_jk_alltraits))

# Check source code
cat("\n=== Source (first 30 lines) ===\n")
src <- capture.output(print(Cal_rg_h2g_jk_alltraits))
cat(head(src, 30), sep="\n")
