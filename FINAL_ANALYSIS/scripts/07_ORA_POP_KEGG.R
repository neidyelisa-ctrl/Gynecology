# Step 7: ORA (Over-Representation Analysis) for POP against KEGG pathways.
#
# We already have GSEA for POP (Script 5). This is a second, different
# method applied to the SAME POP data: instead of using the full ranked
# gene list, we take only the significant genes (same criterion as
# always: raw p < 0.05 and |log2FC| >= 1) and test them with ORA --
# the exact same method we used for SUI (Script 6).
#
# Why do this: comparing POP(GSEA) vs SUI(ORA) pathway overlap directly
# is not a fair comparison, because GSEA and ORA have different
# statistical behavior (GSEA tends to call many more pathways
# "significant" when there's a broad, diffuse signal). Running ORA on
# POP too lets us compare ORA vs ORA -- same method both sides.
#
# Background used here: the full set of genes DESeq2 actually tested
# for POP (the same gene universe behind Script 1's results), NOT the
# whole genome default. Unlike the SUI case, we know exactly which
# genes were tested here, so using that as the custom background is
# the statistically correct choice.

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(dplyr)
})

setwd("E:/POP+SUI FINAL PROJECT")

res <- read.csv("results/01_POP_DESeq2_primary18_results.csv")
res <- res[!is.na(res$pvalue) & !is.na(res$log2FoldChange) & !is.na(res$GeneID), ]

sig_genes <- res$GeneID[res$pvalue < 0.05 & abs(res$log2FoldChange) >= 1]
universe_genes <- res$GeneID

cat("POP significant genes going into ORA:", length(sig_genes), "\n")
cat("POP background (universe) genes:", length(universe_genes), "\n")

# ---- Run ORA against KEGG ----
ora_res <- enrichKEGG(gene         = as.character(sig_genes),
                       universe     = as.character(universe_genes),
                       organism     = "hsa",
                       keyType      = "kegg",
                       pvalueCutoff = 1)   # keep everything, filter ourselves

ora_df <- as.data.frame(ora_res)
write.csv(ora_df, "results/07_ORA_POP_KEGG_full.csv", row.names = FALSE)

sig <- ora_df[ora_df$p.adjust < 0.05, ]
cat("\nTotal KEGG pathways tested:", nrow(ora_df), "\n")
cat("Significant pathways (FDR < 0.05):", nrow(sig), "\n")

saveRDS(ora_res, "results/07_ORA_POP_KEGG_object.rds")
cat("\nSaved: results/07_ORA_POP_KEGG_full.csv\n")
cat("Saved: results/07_ORA_POP_KEGG_object.rds\n")
