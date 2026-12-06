kegg_map <- read.csv("data/KEGG_gene_pathway_mapping_LIVE.csv")
kegg_map$ENTREZID <- as.character(kegg_map$ENTREZID)
kegg_map$PATH <- sprintf("%05d", as.integer(kegg_map$PATH))
kegg_sets <- split(kegg_map$ENTREZID, kegg_map$PATH)
kegg_universe <- unique(kegg_map$ENTREZID)

run_ora <- function(hit_genes, universe_genes, gene_sets, min_gs = 2) {
  hit_genes <- unique(intersect(hit_genes, universe_genes))
  universe_genes <- unique(universe_genes)
  N <- length(universe_genes); n <- length(hit_genes)
  cat("  Hits no universo:", n, "de", N, "\n")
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
cat("=== ORA SUI combinado (up+down juntos), KEGG ao vivo ===\n")
ora_comb <- run_ora(sui_tab$EntrezID, kegg_universe, kegg_sets)
ora_comb_sig <- subset(ora_comb, p.adjust < 0.05)
cat("Vias significativas FDR<0.05:", nrow(ora_comb_sig), "de", nrow(ora_comb), "\n")
write.csv(ora_comb, "results/ORA_SUI_Wei2020_COMBINADO_KEGGLIVE373.csv", row.names = FALSE)

names_df <- read.csv("results/KEGG_pathway_names_confirmed_live.csv")
names_df$PATH <- sprintf("%05d", as.integer(names_df$PATH))
top <- merge(ora_comb_sig, names_df, by="PATH", all.x=TRUE)
top <- top[order(top$pvalue),]
print(top[, c("PATH","Name","Count","pvalue","p.adjust")])

## Compara com POP_Y GSEA
pop_gsea <- read.csv("results/GSEA_fgsea_POP_Y_vs_Control_Y_KEGGLIVE373.csv")
pop_gsea$pathway <- sprintf("%05d", as.integer(pop_gsea$pathway))
pop_sig025 <- subset(pop_gsea, padj < 0.25)
pop_sig005 <- subset(pop_gsea, padj < 0.05)

test_overlap <- function(sig_A, sig_B, tested_A, tested_B, tag) {
  pop_testada <- union(tested_A, tested_B)
  N <- length(pop_testada); m <- length(intersect(sig_A, pop_testada)); n <- N - m
  k <- length(intersect(sig_B, pop_testada))
  x <- length(intersect(intersect(sig_A, pop_testada), intersect(sig_B, pop_testada)))
  pv <- phyper(x - 1, m, n, k, lower.tail = FALSE)
  cat(tag, "- N:", N, "m(POP):", m, "k(SUI):", k, "obs:", x, "esperado:", round(m*k/N,2), "p:", format(pv,digits=4), "\n")
  if (x>0) {
    ov <- intersect(intersect(sig_A, pop_testada), intersect(sig_B, pop_testada))
    d <- merge(data.frame(PATH=ov), pop_gsea[,c("pathway","ES")], by.x="PATH", by.y="pathway")
    d <- merge(d, names_df, by="PATH", all.x=TRUE)
    print(d)
  }
  invisible(x)
}

cat("\n=== Sobreposicao: POP_Y GSEA x SUI-combinado ORA ===\n")
test_overlap(pop_sig025$pathway, ora_comb_sig$PATH, pop_gsea$pathway, ora_comb$PATH, "POP(FDR0.25) x SUI-comb(FDR0.05)")
test_overlap(pop_sig005$pathway, ora_comb_sig$PATH, pop_gsea$pathway, ora_comb$PATH, "POP(FDR0.05) x SUI-comb(FDR0.05)")
