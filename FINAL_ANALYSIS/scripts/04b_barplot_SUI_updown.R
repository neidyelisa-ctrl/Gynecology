# Step 4b: Bar chart of SUI differentially expressed genes (Wei et al. 2020)
# Shows how many UNIQUE genes are up- vs down-regulated in SUI.
# Note: the 184 genes with conflicting probes count in BOTH bars (they
# show both an "up" signal and a "down" signal in the data).

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

setwd("E:/POP+SUI FINAL PROJECT")

combined <- read.csv("data/SUI_Wei2020_up_down_combined.csv")

summary_df <- combined %>%
  filter(!is.na(GeneSymbol)) %>%
  distinct(GeneSymbol, Regulation) %>%
  count(Regulation, name = "n_genes")

summary_df$Regulation <- factor(summary_df$Regulation, levels = c("up", "down"))

p <- ggplot(summary_df, aes(x = Regulation, y = n_genes, fill = Regulation)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = n_genes), vjust = -0.5, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("up" = "#B35B5B", "down" = "#4F6D8C")) +
  scale_x_discrete(labels = c("up" = "Up in SUI", "down" = "Down in SUI")) +
  labs(title = "SUI Differentially Expressed Genes (Wei et al. 2020)",
       x = NULL, y = "Number of unique genes") +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 13))

ggsave("figures/03_barplot_SUI_updown.png", p, width = 6, height = 6, dpi = 300)
cat("Saved: figures/03_barplot_SUI_updown.png\n")
print(summary_df)
