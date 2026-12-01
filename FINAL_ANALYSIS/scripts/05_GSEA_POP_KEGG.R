# Step 5: Preranked GSEA for POP against KEGG pathways.
#
# Unlike Step 1 (DEG analysis), GSEA does NOT filter to "significant"
# genes first. It uses ALL tested genes, ranked from most up-regulated
# to most down-regulated, and asks: "for pathway X, do its member genes
# cluster near the top or bottom of this ranking more than you'd expect
# by chance?" That is a different, complementary question to "which
# individual genes are significant."
#
# We use PRERANKED (gene-set permutation), not classic GSEA, because it
# is robust to the sequencing-depth batch effect in the POP "D"/"Y"
# sample split (classic GSEA reshuffles sample labels and is destabilized
# by that batch structure).

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(dplyr)
})

setwd("E:/POP+SUI FINAL PROJECT")

# KEGG's server is slow to reach from some networks, so we give it more
# time than R's 60-second default before giving up.
options(timeout = 600)

res <- read.csv("results/01_POP_DESeq2_primary18_results.csv")

# ---- Build the ranking metric ----
# We rank by the DESeq2 Wald statistic ('stat'), which already combines
# effect size and its precision into one signed number -- the standard,
# recommended ranking metric for preranked GSEA (better than log2FC alone,
# which ignores how reliable each estimate is).
res <- res[!is.na(res$stat) & !is.na(res$GeneID), ]
ranks <- res$stat
names(ranks) <- as.character(res$GeneID)
ranks <- sort(ranks, decreasing = TRUE)

cat("Genes in ranked list:", length(ranks), "\n")
cat("Top of ranking (most up in POP):\n"); print(head(ranks, 3))
cat("Bottom of ranking (most down in POP):\n"); print(tail(ranks, 3))

# ---- Run preranked GSEA against KEGG ----
# gseKEGG internally: (1) fetches KEGG human ("hsa") pathway gene sets,
# (2) runs fgsea-style gene-set permutation preranked GSEA.
set.seed(42)  # GSEA uses permutations -> fix seed so results are reproducible
gsea_res <- gseKEGG(geneList     = ranks,
                     organism     = "hsa",
                     keyType      = "kegg",   # Entrez IDs
                     pvalueCutoff = 1,        # keep everything, filter later ourselves
                     eps          = 0,
                     seed         = TRUE)

gsea_df <- as.data.frame(gsea_res)
write.csv(gsea_df, "results/05_GSEA_POP_KEGG_full.csv", row.names = FALSE)

sig <- gsea_df[gsea_df$p.adjust < 0.05, ]
cat("\nTotal KEGG pathways tested:", nrow(gsea_df), "\n")
cat("Significant pathways (FDR < 0.05):", nrow(sig), "\n")
cat("  Up (NES > 0):", sum(sig$NES > 0), "| Down (NES < 0):", sum(sig$NES < 0), "\n")

saveRDS(gsea_res, "results/05_GSEA_POP_KEGG_object.rds")
cat("\nSaved: results/05_GSEA_POP_KEGG_full.csv\n")
cat("Saved: results/05_GSEA_POP_KEGG_object.rds (keeps leading-edge gene info for Step 7)\n")
