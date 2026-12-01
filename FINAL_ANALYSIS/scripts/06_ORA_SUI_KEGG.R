# Step 6: ORA (Over-Representation Analysis) for SUI against KEGG pathways.
#
# Different question from GSEA (Script 5): ORA does NOT use a ranking.
# It takes a fixed list of "significant" genes (the 6118 SUI genes from
# Wei et al. 2020, Script 4) and asks, pathway by pathway: "of all the
# genes in this pathway, how many landed in my significant list -- more
# than you'd expect by chance?" That "by chance" expectation is computed
# with a hypergeometric test against a background (the "universe" of
# genes that could have been tested).
#
# Background used here: the default whole human genome annotated in
# KEGG (universe = NULL). We are NOT using the POP RNA-seq gene list as
# background -- that would mix two unrelated experiments (different
# tissue, different patients, different technology) with no statistical
# justification. The original Wei et al. 2020 microarray's own probe
# list is not publicly available (no GEO/ArrayExpress/GitHub deposit
# found), so the whole-genome default is the defensible fallback.

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(dplyr)
})

setwd("E:/POP+SUI FINAL PROJECT")

sig_genes <- read.csv("data/SUI_Wei2020_significant_genes_unique.csv")

# A few genes have no EntrezID (couldn't be mapped) -- drop them, same
# hygiene step we did for the POP data.
sig_genes <- sig_genes[!is.na(sig_genes$EntrezID), ]
cat("SUI significant genes going into ORA:", nrow(sig_genes), "\n")

# ---- Run ORA against KEGG ----
ora_res <- enrichKEGG(gene         = as.character(sig_genes$EntrezID),
                       organism     = "hsa",
                       keyType      = "kegg",
                       pvalueCutoff = 1)   # keep everything, filter ourselves

ora_df <- as.data.frame(ora_res)
write.csv(ora_df, "results/06_ORA_SUI_KEGG_full.csv", row.names = FALSE)

sig <- ora_df[ora_df$p.adjust < 0.05, ]
cat("\nTotal KEGG pathways tested:", nrow(ora_df), "\n")
cat("Significant pathways (FDR < 0.05):", nrow(sig), "\n")

# ---- Remove KEGG's "Human Diseases" category ----
# enrichKEGG's output already tags each pathway with its own KEGG
# top-level category (column 'category'). Pathways under "Human
# Diseases" (e.g. Yersinia infection, Salmonella infection) share a lot
# of generic immune-signaling genes with almost any large gene list --
# they show up as "significant" here not because SUI is related to
# those infections, but because of that shared machinery. Removing this
# whole category (not cherry-picking individual pathways) is standard
# practice and leaves the mechanistically relevant hits.
sig_clean <- sig[sig$category != "Human Diseases", ]
sig_clean <- sig_clean[order(sig_clean$p.adjust), ]
cat("Significant, excluding 'Human Diseases' category:", nrow(sig_clean),
    "of", nrow(sig), "\n")
write.csv(sig_clean, "results/06_ORA_SUI_KEGG_significant_clean.csv", row.names = FALSE)

saveRDS(ora_res, "results/06_ORA_SUI_KEGG_object.rds")
cat("\nSaved: results/06_ORA_SUI_KEGG_full.csv\n")
cat("Saved: results/06_ORA_SUI_KEGG_significant_clean.csv\n")
cat("Saved: results/06_ORA_SUI_KEGG_object.rds\n")
