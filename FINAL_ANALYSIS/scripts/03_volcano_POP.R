# Step 3: Volcano plot for the POP primary-design DEG results.
# A volcano plot shows, for every gene: how MUCH it changed (x-axis,
# log2 fold change) vs how CONFIDENT we are that it changed (y-axis,
# -log10 p-value). Genes far from the middle and high up are the
# strongest, most significant hits.

suppressPackageStartupMessages({
  library(ggplot2)
})

setwd("E:/POP+SUI FINAL PROJECT")

res <- read.csv("results/01_POP_DESeq2_primary18_results.csv")

# Classify each gene using the same criterion as the thesis:
# significant = raw p < 0.05 AND |log2FC| >= 1 (equivalent to FC >= 2.0)
res$status <- "Not significant"
res$status[res$pvalue < 0.05 & res$log2FoldChange >= 1]  <- "Up in POP"
res$status[res$pvalue < 0.05 & res$log2FoldChange <= -1] <- "Down in POP"
res$status <- factor(res$status, levels = c("Up in POP", "Down in POP", "Not significant"))

p <- ggplot(res, aes(x = log2FoldChange, y = -log10(pvalue), color = status)) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(values = c("Up in POP" = "#B35B5B",
                                 "Down in POP" = "#4F6D8C",
                                 "Not significant" = "grey80")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  labs(title = "POP vs Control - Differential Expression (GSE208261, 18-sample design)",
       x = "log2 Fold Change",
       y = "-log10(p-value)",
       color = NULL) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 13))

ggsave("figures/01_volcano_POP_primary18.png", p, width = 8, height = 6, dpi = 300)
cat("Saved: figures/01_volcano_POP_primary18.png\n")
cat("Up:", sum(res$status == "Up in POP"),
    "| Down:", sum(res$status == "Down in POP"),
    "| Not significant:", sum(res$status == "Not significant"), "\n")
