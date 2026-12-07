# =============================================================================
# Resolvendo a divergencia com a outra sessao: troca minSize=5->10 E
# maxSize=200->500 no fgsea (convencao do gseKEGG/clusterProfiler), ja que o
# teste de sensibilidade anterior mostrou que maxSize e quem realmente muda o
# resultado (minSize sozinho quase nao muda nada: 0.203->0.165; maxSize=500
# e quem derruba o p-valor pra ~0.0003-0.0008).
# POP: GSEA preranked a FDR<0,25. SUI: ORA a FDR<0,05 (limiares pedidos).
# =============================================================================

suppressMessages(library(fgsea))
set.seed(2024)

kegg_map <- read.csv("data/KEGG_gene_pathway_mapping_LIVE.csv")
kegg_map$ENTREZID <- as.character(kegg_map$ENTREZID)
kegg_map$PATH <- sprintf("%05d", as.integer(kegg_map$PATH))
kegg_sets <- split(kegg_map$ENTREZID, kegg_map$PATH)

pop_res <- read.csv("results/POP_D_vs_Control_Y_v2_fullDEseq2_completo.csv")
pop_res$GeneID <- as.character(pop_res$GeneID)
pop_res <- pop_res[!is.na(pop_res$stat), ]
ranks <- setNames(pop_res$stat, pop_res$GeneID)

cat("=== fgsea com minSize=10, maxSize=500 (POP_D vs Controle_Y) ===\n")
pop_gsea <- fgsea(pathways = kegg_sets, stats = ranks, minSize = 10, maxSize = 500, eps = 0)
pop_gsea <- as.data.frame(pop_gsea[order(pop_gsea$pval), ])
pop_gsea$leadingEdge <- sapply(pop_gsea$leadingEdge, paste, collapse = "/")
write.csv(pop_gsea, "results/GSEA_fgsea_POP_D_vs_Control_Y_minSize10_maxSize500.csv", row.names = FALSE)
cat("Vias testadas:", nrow(pop_gsea), "| FDR<0.25:", sum(pop_gsea$padj<0.25, na.rm=TRUE), "\n\n")

pop_sig025 <- subset(pop_gsea, padj < 0.25)

ora_up <- read.csv("results/ORA_SUI_Wei2020_UP_KEGGLIVE373.csv")
ora_up$PATH <- sprintf("%05d", as.integer(ora_up$PATH))
ora_up_sig <- subset(ora_up, p.adjust < 0.05)
ora_down <- read.csv("results/ORA_SUI_Wei2020_DOWN_KEGGLIVE373.csv")
ora_down$PATH <- sprintf("%05d", as.integer(ora_down$PATH))
ora_down_sig <- subset(ora_down, p.adjust < 0.05)
cat("SUI UP significativas (FDR<0.05):", nrow(ora_up_sig), "| SUI DOWN significativas:", nrow(ora_down_sig), "\n\n")

names_df <- read.csv("results/KEGG_pathway_names_confirmed_live.csv")
names_df$PATH <- sprintf("%05d", as.integer(names_df$PATH))

report_shared <- function(pop_sig, sui_sig, tag, expected_sign) {
  common <- intersect(pop_sig$pathway, sui_sig$PATH)
  cat(tag, "- POP sig:", nrow(pop_sig), "| SUI sig:", nrow(sui_sig), "| Compartilhadas:", length(common), "\n")
  if (length(common) == 0) return(data.frame())
  out <- merge(pop_sig[pop_sig$pathway %in% common, c("pathway","ES","NES","padj")],
               sui_sig[sui_sig$PATH %in% common, c("PATH","Count","pvalue","p.adjust")],
               by.x = "pathway", by.y = "PATH")
  out <- merge(out, names_df, by.x = "pathway", by.y = "PATH", all.x = TRUE)
  out$Concordante <- sign(out$ES) == expected_sign
  out[order(out$ES), ]
}

shared_up <- report_shared(pop_sig025, ora_up_sig, "POP(FDR0.25) x SUI-UP(FDR0.05)", 1)
shared_down <- report_shared(pop_sig025, ora_down_sig, "POP(FDR0.25) x SUI-DOWN(FDR0.05)", -1)

if (nrow(shared_up) > 0) { cat("\n"); print(shared_up[, c("pathway","Name","ES","Concordante")]); write.csv(shared_up, "results/Vias_compartilhadas_POP_D_Y_minSize10max500_vs_SUI_UP.csv", row.names = FALSE) }
if (nrow(shared_down) > 0) { cat("\n"); print(shared_down[, c("pathway","Name","ES","Concordante")]); write.csv(shared_down, "results/Vias_compartilhadas_POP_D_Y_minSize10max500_vs_SUI_DOWN.csv", row.names = FALSE) }

n_up <- nrow(shared_up); n_down <- nrow(shared_down)
conc_up <- if (n_up>0) sum(shared_up$Concordante) else 0
conc_down <- if (n_down>0) sum(shared_down$Concordante) else 0
cat("\n--- Concordancia de direcao ---\n")
if (n_up>0) cat("UP:", conc_up, "de", n_up, sprintf("(%.1f%%)\n", 100*conc_up/n_up))
if (n_down>0) cat("DOWN:", conc_down, "de", n_down, sprintf("(%.1f%%)\n", 100*conc_down/n_down))
if ((n_up+n_down)>0) cat("COMBINADO:", conc_up+conc_down, "de", n_up+n_down, sprintf("(%.1f%%)\n", 100*(conc_up+conc_down)/(n_up+n_down)))

test_overlap_pathways <- function(sig_A, sig_B, tested_A, tested_B, tag) {
  pop_testada <- union(tested_A, tested_B)
  N <- length(pop_testada); m <- length(intersect(sig_A, pop_testada)); n <- N - m
  k <- length(intersect(sig_B, pop_testada))
  x <- length(intersect(intersect(sig_A, pop_testada), intersect(sig_B, pop_testada)))
  pv <- phyper(x - 1, m, n, k, lower.tail = FALSE)
  jacc <- x / (m + k - x)
  cat(tag, "- N:", N, "m(POP):", m, "k(SUI):", k, "obs:", x,
      "esperado:", round(m*k/N,2), "Jaccard:", round(jacc,4), "p-valor:", format(pv, digits=5), "\n")
  data.frame(N=N, m=m, k=k, obs=x, jaccard=jacc, pvalue=pv)
}

cat("\n--- Significancia da sobreposicao (hipergeometrico), FDR POP<0.25, FDR SUI<0.05 ---\n")
h_down <- test_overlap_pathways(pop_sig025$pathway, ora_down_sig$PATH, pop_gsea$pathway, ora_down$PATH, "POP(FDR0.25) x SUI-DOWN")
h_up <- test_overlap_pathways(pop_sig025$pathway, ora_up_sig$PATH, pop_gsea$pathway, ora_up$PATH, "POP(FDR0.25) x SUI-UP")

resumo <- rbind(cbind(comparacao="POP_FDR025_x_SUI_DOWN_FDR005", h_down), cbind(comparacao="POP_FDR025_x_SUI_UP_FDR005", h_up))
write.csv(resumo, "results/Resumo_minSize10_maxSize500_POP_D_vs_SUI.csv", row.names = FALSE)

cat("\n=== FIM DO SCRIPT ===\n")
