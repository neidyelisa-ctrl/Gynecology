# Step 4: Extract the SUI significant gene list from Wei et al. 2020,
# Table S2 (mRNA). This is the input for ORA later (Step 5).
#
# The file has two sheets: "up_Sui_vs_Ctrl" and "down_Sui_vs_Ctrl".
# Each sheet's real header row (ProbeName, P-value, FDR, Fold Change,
# Regulation, GeneSymbol, EntrezID, ...) starts after a block of
# comment lines, so we skip the first 17 rows.

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
})

setwd("E:/POP+SUI FINAL PROJECT")

path <- "data/Wei2020_TableS2_mRNA.xls"

up   <- read_excel(path, sheet = "up_Sui_vs_Ctrl",   skip = 17)
down <- read_excel(path, sheet = "down_Sui_vs_Ctrl", skip = 17)

cat("Up-regulated probes:", nrow(up), "| unique genes:", n_distinct(up$GeneSymbol), "\n")
cat("Down-regulated probes:", nrow(down), "| unique genes:", n_distinct(down$GeneSymbol), "\n")

up$Regulation   <- "up"
down$Regulation <- "down"

# Combine, keep only the columns we actually need downstream
keep_cols <- c("GeneSymbol", "EntrezID", "Fold Change", "P-value", "FDR", "Regulation")
combined <- bind_rows(up[keep_cols], down[keep_cols])

# Some genes are measured by multiple probes. If a gene shows up with
# BOTH "up" and "down" probes (conflicting signal), that's ambiguous --
# we document it, and for the overall significant-gene list used in ORA
# we keep it once (direction doesn't matter for a plain hypergeometric
# ORA test, which only asks "is this gene on the significant list or not").
both_dir <- intersect(up$GeneSymbol, down$GeneSymbol)
cat("Genes with conflicting probes (appear in both up and down):", length(both_dir), "\n")

sig_genes_df <- combined %>%
  filter(!is.na(GeneSymbol)) %>%
  distinct(GeneSymbol, EntrezID, .keep_all = FALSE) %>%
  distinct(GeneSymbol, .keep_all = TRUE)

cat("\nFinal unique significant gene list (for ORA):", nrow(sig_genes_df), "genes\n")

write.csv(combined,     "data/SUI_Wei2020_up_down_combined.csv", row.names = FALSE)
write.csv(sig_genes_df, "data/SUI_Wei2020_significant_genes_unique.csv", row.names = FALSE)

cat("\nSaved: data/SUI_Wei2020_up_down_combined.csv (all probes, with direction)\n")
cat("Saved: data/SUI_Wei2020_significant_genes_unique.csv (unique gene list for ORA input)\n")
