# =============================================================================
# A pedido da usuaria: refazer o ORA de SUI (Wei 2020) SEPARANDO up e down,
# em vez da lista unica (combinada) usada antes. Mesmo universo (5.868
# genes com >=1 anotacao KEGG, arquivo da usuaria) e mesmo FDR<0,05.
# Reaproveita o GSEA do POP ja calculado (18 amostras, rowSums>=10) sem
# recalcular - so repete o passo 5/6 (sobreposicao + hipergeometrico) para
# cada lista (up, down) separadamente.
# =============================================================================

kegg_map <- read.csv("data/KEGG_gene_pathway_mapping_usuaria.csv")
kegg_map$ENTREZID <- as.character(kegg_map$ENTREZID)
kegg_map$PATH <- sprintf("%05d", as.integer(kegg_map$PATH))
kegg_sets <- split(kegg_map$ENTREZID, kegg_map$PATH)
kegg_universe <- unique(kegg_map$ENTREZID)

run_ora <- function(hit_genes, universe_genes, gene_sets, min_gs = 2) {
  hit_genes <- unique(intersect(hit_genes, universe_genes))
  universe_genes <- unique(universe_genes)
  N <- length(universe_genes); n <- length(hit_genes)
  cat("  Hits no universo:", n, "de", N, "genes do universo\n")
  valid <- gene_sets[sapply(gene_sets, length) >= 1]
  res <- lapply(names(valid), function(p) {
    g <- intersect(valid[[p]], universe_genes); M <- length(g)
    if (M < min_gs) return(NULL)
    h <- intersect(g, hit_genes); k <- length(h)
    if (k == 0) return(NULL)
    pv <- phyper(k - 1, M, N - M, n, lower.tail = FALSE)
    data.frame(PATH = p, Count = k, M = M, N = N, n = n, pvalue = pv, geneID = paste(h, collapse = "/"))
  })
  res <- do.call(rbind, res)
  res$p.adjust <- p.adjust(res$pvalue, "BH")
  res[order(res$pvalue), ]
}

sui_tab <- read.csv("results/SUI_43032_2020_144_combined_deduplicated.csv")
sui_tab$EntrezID <- as.character(sui_tab$EntrezID)
sui_up <- subset(sui_tab, Regulation == "up")
sui_down <- subset(sui_tab, Regulation == "down")
cat("SUI up:", nrow(sui_up), "genes | SUI down:", nrow(sui_down), "genes\n\n")

cat("=== ORA - SUI UP ===\n")
ora_up <- run_ora(sui_up$EntrezID, kegg_universe, kegg_sets)
ora_up_sig <- subset(ora_up, p.adjust < 0.05)
cat("Vias significativas a FDR<0.05:", nrow(ora_up_sig), "de", nrow(ora_up), "testadas\n")
write.csv(ora_up, "results/ORA_SUI_Wei2020_UP_KEGG.csv", row.names = FALSE)
print(head(ora_up_sig[, c("PATH","Count","M","pvalue","p.adjust")], 20))

cat("\n=== ORA - SUI DOWN ===\n")
ora_down <- run_ora(sui_down$EntrezID, kegg_universe, kegg_sets)
ora_down_sig <- subset(ora_down, p.adjust < 0.05)
cat("Vias significativas a FDR<0.05:", nrow(ora_down_sig), "de", nrow(ora_down), "testadas\n")
write.csv(ora_down, "results/ORA_SUI_Wei2020_DOWN_KEGG.csv", row.names = FALSE)
print(head(ora_down_sig[, c("PATH","Count","M","pvalue","p.adjust")], 20))

## -----------------------------------------------------------------------
## Sobreposicao com o GSEA do POP ja calculado (18 amostras, rowSums>=10)
## -----------------------------------------------------------------------
pop_gsea <- read.csv("results/GSEA_POP_GSE208261_18samples_rowSums10_KEGG.csv")
pop_gsea$PATH <- sprintf("%05d", as.integer(pop_gsea$PATH))
pop_sig025 <- subset(pop_gsea, p.adjust < 0.25)
pop_sig005 <- subset(pop_gsea, p.adjust < 0.05)

test_overlap_pathways <- function(sig_A, sig_B, tested_A, tested_B, tag) {
  pop_testada <- union(tested_A, tested_B)
  N <- length(pop_testada)
  m <- length(intersect(sig_A, pop_testada))
  n <- N - m
  k <- length(intersect(sig_B, pop_testada))
  x <- length(intersect(intersect(sig_A, pop_testada), intersect(sig_B, pop_testada)))
  pv <- phyper(x - 1, m, n, k, lower.tail = FALSE)
  cat(tag, "\n")
  cat("  Populacao:", N, "| Vias sig. POP:", m, "| Vias sig. SUI:", k,
      "| Sobreposicao:", x, "| p-valor:", format(pv, digits = 4), "\n")
  if (x > 0) {
    ov <- intersect(intersect(sig_A, pop_testada), intersect(sig_B, pop_testada))
    cat("  Vias compartilhadas:", paste(ov, collapse = ", "), "\n")
  }
  cat("\n")
  data.frame(N = N, vias_sig_POP = m, vias_sig_SUI = k, sobreposicao = x, pvalue = pv)
}

cat("\n=== Sobreposicao: POP GSEA x SUI ORA UP ===\n")
r1 <- test_overlap_pathways(pop_sig025$PATH, ora_up_sig$PATH, pop_gsea$PATH, ora_up$PATH, "POP(FDR<0.25) x SUI-UP(FDR<0.05)")
r2 <- test_overlap_pathways(pop_sig005$PATH, ora_up_sig$PATH, pop_gsea$PATH, ora_up$PATH, "POP(FDR<0.05) x SUI-UP(FDR<0.05)")

cat("=== Sobreposicao: POP GSEA x SUI ORA DOWN ===\n")
r3 <- test_overlap_pathways(pop_sig025$PATH, ora_down_sig$PATH, pop_gsea$PATH, ora_down$PATH, "POP(FDR<0.25) x SUI-DOWN(FDR<0.05)")
r4 <- test_overlap_pathways(pop_sig005$PATH, ora_down_sig$PATH, pop_gsea$PATH, ora_down$PATH, "POP(FDR<0.05) x SUI-DOWN(FDR<0.05)")

summary_df <- rbind(
  cbind(comparacao = "POP_FDR025_x_SUI_UP_FDR005", r1),
  cbind(comparacao = "POP_FDR005_x_SUI_UP_FDR005", r2),
  cbind(comparacao = "POP_FDR025_x_SUI_DOWN_FDR005", r3),
  cbind(comparacao = "POP_FDR005_x_SUI_DOWN_FDR005", r4)
)
write.csv(summary_df, "results/Teste_hipergeometrico_sobreposicao_vias_POP_SUI_up_down.csv", row.names = FALSE)

cat("=== FIM DO SCRIPT ===\n")
