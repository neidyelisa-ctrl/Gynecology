# Step 2: Sensitivity analysis for POP (GSE208261)
# Full 24-sample dataset, design = ~tissue + group
#
# This is the robustness check for the tissue-composition confound.
# Instead of EXCLUDING the ligament Controls (as the primary 18-sample
# design does), we KEEP all 24 samples and tell the model which tissue
# each sample is. The model then estimates the "tissue" effect and the
# "group" (disease) effect separately -- the reported group effect is
# the POP-vs-Control difference AFTER statistically removing the part
# explained by tissue identity.
#
# We compare this to the primary 18-sample result: if the two agree,
# that is strong evidence the primary result is not an artifact of the
# tissue confound.

suppressPackageStartupMessages({
  library(DESeq2)
})

# ---- 0. Set the working directory ----
# Change this to wherever YOU put the FINAL_ANALYSIS folder.
setwd("/home/user/Gynecology/FINAL_ANALYSIS")

counts <- read.delim("data/GSE208261_raw_counts.tsv", row.names = 1, check.names = FALSE)
meta   <- read.csv("data/GSE208261_metadata_clean.csv", row.names = 1, stringsAsFactors = FALSE)
counts <- counts[, rownames(meta)]
stopifnot(all(colnames(counts) == rownames(meta)))

cat("Full design samples:", ncol(counts), "\n")
print(table(meta$group, meta$tissue))

meta$group  <- factor(meta$group,  levels = c("Control", "POP"))
meta$tissue <- factor(meta$tissue, levels = c("vaginal_wall", "ligament"))

# design = ~tissue + group: tissue is fit FIRST, so its effect is
# estimated and "accounted for" before the group coefficient is computed.
dds <- DESeqDataSetFromMatrix(countData = counts,
                               colData   = meta,
                               design    = ~ tissue + group)

keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
cat("Genes kept after low-count filtering:", nrow(dds), "out of", nrow(counts), "\n")

dds <- DESeq(dds)

# We want the "group" coefficient (POP vs Control), adjusted for tissue
res <- results(dds, contrast = c("group", "POP", "Control"))
res_df <- as.data.frame(res)
res_df$GeneID <- rownames(res_df)
res_df <- res_df[order(res_df$pvalue), ]

write.csv(res_df, "results/02_POP_DESeq2_tissue_adjusted_24samples.csv", row.names = FALSE)

cat("\n--- Summary (tissue-adjusted, 24 samples) ---\n")
cat("Total genes tested:", nrow(res_df), "\n")
cat("Significant (padj < 0.05):", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
cat("Significant (raw p < 0.05, |log2FC| >= 1):",
    sum(res_df$pvalue < 0.05 & abs(res_df$log2FoldChange) >= 1, na.rm = TRUE), "\n")

# ---- Compare to the primary 18-sample result ----
primary <- read.csv("results/01_POP_DESeq2_primary18_results.csv")
primary_sig <- primary$GeneID[primary$pvalue < 0.05 & abs(primary$log2FoldChange) >= 1 & !is.na(primary$pvalue)]
adjusted_sig <- res_df$GeneID[res_df$pvalue < 0.05 & abs(res_df$log2FoldChange) >= 1 & !is.na(res_df$pvalue)]

overlap <- intersect(primary_sig, adjusted_sig)
cat("\n--- Robustness check: primary (18-sample) vs tissue-adjusted (24-sample) ---\n")
cat("Primary design significant genes:", length(primary_sig), "\n")
cat("Tissue-adjusted significant genes:", length(adjusted_sig), "\n")
cat("Overlap:", length(overlap),
    sprintf("(%.1f%% of primary genes also found in tissue-adjusted)",
            100 * length(overlap) / length(primary_sig)), "\n")

saveRDS(dds, "results/02_POP_dds_tissue_adjusted.rds")

cat("\nSaved: results/02_POP_DESeq2_tissue_adjusted_24samples.csv\n")
cat("Saved: results/02_POP_dds_tissue_adjusted.rds\n")
