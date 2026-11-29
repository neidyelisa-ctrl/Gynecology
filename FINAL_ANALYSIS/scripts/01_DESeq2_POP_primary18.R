# Step 1: Differential expression analysis for POP (GSE208261)
# PRIMARY design: 18 samples (Control_Y + POP_D + POP_Y), excluding the
# 6 ligament Controls (Control_D) to avoid the tissue-composition confound.
#
# Method: DESeq2 (negative binomial model for RNA-seq raw counts).

suppressPackageStartupMessages({
  library(DESeq2)
})

# ---- 0. Set the working directory ----
# This tells R exactly which folder to treat as "home base" -- every
# relative path below (like "data/...") is looked up starting FROM HERE.
# IMPORTANT: this path is specific to THIS computer (the Linux sandbox).
# On YOUR computer, you must change it to wherever you put the
# FINAL_ANALYSIS folder, e.g. on Windows something like:
#   setwd("C:/Users/Neidyelisa/Documents/FINAL_ANALYSIS")
setwd("/home/user/Gynecology/FINAL_ANALYSIS")

# ---- 1. Load data ----
counts <- read.delim("data/GSE208261_raw_counts.tsv", row.names = 1, check.names = FALSE)
meta   <- read.csv("data/GSE208261_metadata_clean.csv", row.names = 1, stringsAsFactors = FALSE)

# Keep sample order in counts matching metadata exactly (DESeq2 requires this)
counts <- counts[, rownames(meta)]
stopifnot(all(colnames(counts) == rownames(meta)))

# ---- 2. Subset to the PRIMARY 18-sample design ----
meta_18   <- meta[meta$include_primary18, ]
counts_18 <- counts[, rownames(meta_18)]

cat("Primary design samples:", ncol(counts_18), "\n")
print(table(meta_18$group))

# ---- 3. Build DESeq2 dataset ----
# design = ~group  ->  we are testing the effect of POP vs Control
meta_18$group <- factor(meta_18$group, levels = c("Control", "POP"))  # Control = reference
dds <- DESeqDataSetFromMatrix(countData = counts_18,
                               colData   = meta_18,
                               design    = ~ group)

# ---- 4. Filter out genes with very low counts across all samples ----
# Keeps genes with at least 10 reads total across the 18 samples.
# This is standard practice: genes with near-zero counts everywhere add
# noise and multiple-testing burden without any real power to detect them.
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
cat("Genes kept after low-count filtering:", nrow(dds), "out of", nrow(counts_18), "\n")

# ---- 5. Run DESeq2 ----
dds <- DESeq(dds)

# ---- 6. Extract results: POP vs Control ----
res <- results(dds, contrast = c("group", "POP", "Control"))
res_df <- as.data.frame(res)
res_df$GeneID <- rownames(res_df)
res_df <- res_df[order(res_df$pvalue), ]

write.csv(res_df, "results/01_POP_DESeq2_primary18_results.csv", row.names = FALSE)

cat("\n--- Summary ---\n")
cat("Total genes tested:", nrow(res_df), "\n")
cat("Significant (padj < 0.05):", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
cat("Significant (raw p < 0.05, |log2FC| >= 1):",
    sum(res_df$pvalue < 0.05 & abs(res_df$log2FoldChange) >= 1, na.rm = TRUE), "\n")

saveRDS(dds, "results/01_POP_dds_primary18.rds")
cat("\nSaved: results/01_POP_DESeq2_primary18_results.csv\n")
cat("Saved: results/01_POP_dds_primary18.rds (for later use, e.g. tissue-adjusted model)\n")
