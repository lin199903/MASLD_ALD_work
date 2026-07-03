suppressPackageStartupMessages(library(pleioh2g))
cat("pleioh2g version:", as.character(packageVersion("pleioh2g")), "\n\n")

cat("--- Cal_rg_h2g_alltraits args ---\n")
print(args(Cal_rg_h2g_alltraits))

cat("\n--- pleiotropyh2_cor_computing_single args ---\n")
print(args(pleiotropyh2_cor_computing_single))

cat("\n--- pruning_pleioh2g_wrapper args ---\n")
print(args(pruning_pleioh2g_wrapper))

cat("\n--- Installed functions ---\n")
print(ls("package:pleioh2g"))
