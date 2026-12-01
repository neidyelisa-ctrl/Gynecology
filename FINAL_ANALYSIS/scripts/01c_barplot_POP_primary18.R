# Step 1c: Bar chart of POP differentially expressed genes (primary 18-sample design)
# Same style/colors as the SUI bar chart (Script 4b), so the two can be
# compared side by side.

suppressPackageStartupMessages({
  library(ggplot2)
})

setwd("E:/POP+SUI FINAL PROJECT")

res <- read.csv("results/01_POP_DESeq2_primary18_results.csv")

# Same significance criterion as always: raw p < 0.05 AND |log2FC| >= 1
res$status <- "Not significant"
res$status[res$pvalue < 0.05 & res$log2FoldChange >= 1]  <- "up"
res$status[res$pvalue < 0.05 & res$log2FoldChange <= -1] <- "down"

summary_df <- as.data.frame(table(res$status[res$status != "Not significant"]))
names(summary_df) <- c("Regulation", "n_genes")
summary_df$Regulation <- factor(summary_df$Regulation, levels = c("up", "down"))

p <- ggplot(summary_df, aes(x = Regulation, y = n_genes, fill = Regulation)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = n_genes), vjust = -0.5, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("up" = "#B35B5B", "down" = "#4F6D8C")) +
  scale_x_discrete(labels = c("up" = "Up in POP", "down" = "Down in POP")) +
  labs(title = "POP Differentially Expressed Genes (GSE208261)",
       x = NULL, y = "Number of genes") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 13))

ggsave("figures/01c_barplot_POP_primary18.png", p, width = 6, height = 6, dpi = 300)
cat("Saved: figures/01c_barplot_POP_primary18.png\n")
print(summary_df)
