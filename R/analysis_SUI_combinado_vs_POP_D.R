ora_comb <- read.csv("results/ORA_SUI_Wei2020_COMBINADO_KEGGLIVE373.csv")
ora_comb$PATH <- sprintf("%05d", as.integer(ora_comb$PATH))
ora_comb_sig <- subset(ora_comb, p.adjust < 0.05)

pop_gsea <- read.csv("results/GSEA_fgsea_POP_D_vs_Control_Y_v2_KEGGLIVE373.csv")
pop_gsea$pathway <- sprintf("%05d", as.integer(pop_gsea$pathway))
pop_sig025 <- subset(pop_gsea, padj < 0.25)
pop_sig005 <- subset(pop_gsea, padj < 0.05)

names_df <- read.csv("results/KEGG_pathway_names_confirmed_live.csv")
names_df$PATH <- sprintf("%05d", as.integer(names_df$PATH))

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

cat("=== Sobreposicao: POP_D GSEA x SUI-combinado ORA ===\n")
test_overlap(pop_sig025$pathway, ora_comb_sig$PATH, pop_gsea$pathway, ora_comb$PATH, "POP(FDR0.25) x SUI-comb(FDR0.05)")
test_overlap(pop_sig005$pathway, ora_comb_sig$PATH, pop_gsea$pathway, ora_comb$PATH, "POP(FDR0.05) x SUI-comb(FDR0.05)")
