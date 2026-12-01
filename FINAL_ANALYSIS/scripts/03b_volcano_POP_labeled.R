# Step 3b: Volcano plot for POP (primary design), with the top
# significant genes labeled by their real gene symbol (not just the
# numeric Entrez ID).

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

setwd("E:/POP+SUI FINAL PROJECT")

res <- read.csv("results/01_POP_DESeq2_primary18_results.csv")

# Same significance criterion as always
res$status <- "Not significant"
res$status[res$pvalue < 0.05 & res$log2FoldChange >= 1]  <- "Up in POP"
res$status[res$pvalue < 0.05 & res$log2FoldChange <= -1] <- "Down in POP"
res$status <- factor(res$status, levels = c("Up in POP", "Down in POP", "Not significant"))

# Convert Entrez GeneID -> human-readable gene symbol (e.g. "105375520" -> "MUC5B")
res$symbol <- mapIds(org.Hs.eg.db,
                      keys = as.character(res$GeneID),
                      column = "SYMBOL",
                      keytype = "ENTREZID",
                      multiVals = "first")

# Label only the top 50 most significant genes (otherwise the plot becomes unreadable)
res_ordered <- res[order(res$pvalue), ]
top_genes <- head(res_ordered[res_ordered$status != "Not significant", ], 50)

p <- ggplot(res, aes(x = log2FoldChange, y = -log10(pvalue), color = status)) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(values = c("Up in POP" = "#B35B5B",
                                 "Down in POP" = "#4F6D8C",
                                 "Not significant" = "grey80")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_text_repel(data = top_genes, aes(label = symbol),
                   color = "black", size = 2.8, max.overlaps = 30) +
  labs(title = "POP vs Control - Top Genes (GSE208261, 18-sample design)",
       x = "log2 Fold Change",
       y = "-log10(p-value)",
       color = NULL) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 13))

ggsave("figures/01b_volcano_POP_labeled.png", p, width = 12, height = 9, dpi = 300)
cat("Saved: figures/01b_volcano_POP_labeled.png\n")
cat("\nTop 50 labeled genes:\n")
print(top_genes[, c("symbol", "log2FoldChange", "pvalue")])
