# Step 9: ORA for SUI against KEGG pathways, split by direction (up/down).
#
# Script 6 ran ORA on SUI's significant genes as ONE combined list (up+down
# together). That dilutes/masks pathways where the biological signal is
# predominantly in ONE direction: a pathway driven mostly by down-regulated
# genes gets watered down by unrelated up-regulated genes mixed into the
# same test. Splitting by direction BEFORE running ORA keeps that signal
# clean, and -- critically -- lets us check DIRECTION concordance against
# POP's GSEA (which is signed: NES > 0 = up in POP, NES < 0 = down in POP).
#
# Background used here: same as Script 6 (default whole-genome KEGG
# universe, universe = NULL) -- clusterProfiler fetches the pathway gene
# sets live from KEGG's REST API every time this runs, so this already
# reflects the current KEGG (we verified: 373 human pathways, 9498 genes,
# same as a fresh direct KEGG query). No separate background file needed.

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(dplyr)
})

setwd("E:/POP+SUI FINAL PROJECT")

sui <- read.csv("data/SUI_Wei2020_up_down_combined.csv")
sui <- sui[!is.na(sui$EntrezID), ]

sui_up   <- unique(as.character(sui$EntrezID[sui$Regulation == "up"]))
sui_down <- unique(as.character(sui$EntrezID[sui$Regulation == "down"]))
cat("SUI up genes:", length(sui_up), "| SUI down genes:", length(sui_down), "\n")

# ---- Run ORA separately on each direction ----
ora_up <- enrichKEGG(gene = sui_up, organism = "hsa", keyType = "kegg",
                      pvalueCutoff = 1, qvalueCutoff = 1)   # keep everything, filter ourselves
ora_down <- enrichKEGG(gene = sui_down, organism = "hsa", keyType = "kegg",
                        pvalueCutoff = 1, qvalueCutoff = 1)

up_df   <- as.data.frame(ora_up)
down_df <- as.data.frame(ora_down)

cat("\nSUI UP  : tested", nrow(up_df),   "| significant (FDR<0.05):", sum(up_df$p.adjust < 0.05), "\n")
cat("SUI DOWN: tested", nrow(down_df), "| significant (FDR<0.05):", sum(down_df$p.adjust < 0.05), "\n")

# ---- Same "Human Diseases" category filter as Script 6 ----
up_clean   <- up_df[is.na(up_df$category)   | up_df$category   != "Human Diseases", ]
down_clean <- down_df[is.na(down_df$category) | down_df$category != "Human Diseases", ]

up_sig   <- up_clean[up_clean$p.adjust < 0.05, ]
down_sig <- down_clean[down_clean$p.adjust < 0.05, ]
up_sig   <- up_sig[order(up_sig$p.adjust), ]
down_sig <- down_sig[order(down_sig$p.adjust), ]

cat("\nAfter excluding 'Human Diseases' category:\n")
cat("SUI UP  significant:", nrow(up_sig),   "\n")
cat("SUI DOWN significant:", nrow(down_sig), "\n")

write.csv(up_df,   "results/09_ORA_SUI_KEGG_UP_full.csv",   row.names = FALSE)
write.csv(down_df, "results/09_ORA_SUI_KEGG_DOWN_full.csv", row.names = FALSE)
write.csv(up_sig,   "results/09_ORA_SUI_KEGG_UP_significant_clean.csv",   row.names = FALSE)
write.csv(down_sig, "results/09_ORA_SUI_KEGG_DOWN_significant_clean.csv", row.names = FALSE)

cat("\nSaved: results/09_ORA_SUI_KEGG_UP_full.csv\n")
cat("Saved: results/09_ORA_SUI_KEGG_DOWN_full.csv\n")
cat("Saved: results/09_ORA_SUI_KEGG_UP_significant_clean.csv\n")
cat("Saved: results/09_ORA_SUI_KEGG_DOWN_significant_clean.csv\n")
