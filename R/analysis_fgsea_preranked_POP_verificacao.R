# =============================================================================
# Verificacao independente do GSEA caseiro (permutacao escrita do zero nos
# scripts anteriores desta sessao) usando o pacote `fgsea` real do
# Bioconductor (metodo padrao, peer-reviewed, usado universalmente pra GSEA
# preranked - Korotkevich et al. 2021). Mesmo ranking do POP (estatistica de
# Wald do DESeq2, 18 amostras tissue-matched, filtro rowSums>=10) e mesmo
# fundo KEGG atualizado (373 vias, baixado ao vivo pela usuaria).
# =============================================================================

suppressMessages(library(fgsea))
set.seed(2024)

## KEGG gene sets (mesma fonte ja usada: mapeamento ao vivo, 373 vias)
kegg_map <- read.csv("data/KEGG_gene_pathway_mapping_LIVE.csv")
kegg_map$ENTREZID <- as.character(kegg_map$ENTREZID)
kegg_map$PATH <- sprintf("%05d", as.integer(kegg_map$PATH))
kegg_sets <- split(kegg_map$ENTREZID, kegg_map$PATH)
cat("KEGG (ao vivo):", length(kegg_sets), "vias\n\n")

## Ranking do POP: mesmo resultado DESeq2 ja calculado (18 amostras
## tissue-matched, rowSums>=10) - reusado sem recalcular.
pop_res <- read.csv("results/POP_GSE208261_18samples_rowSums10_DESeq2_completo.csv")
pop_res$GeneID <- as.character(pop_res$GeneID)
pop_res <- pop_res[!is.na(pop_res$stat), ]
ranks <- setNames(pop_res$stat, pop_res$GeneID)
cat("Genes no ranking:", length(ranks), "\n\n")

fg <- fgsea(pathways = kegg_sets, stats = ranks, minSize = 5, maxSize = 200, eps = 0)
fg <- fg[order(fg$pval), ]
fg_df <- as.data.frame(fg)
fg_df$leadingEdge <- sapply(fg_df$leadingEdge, paste, collapse = "/")
write.csv(fg_df, "results/fgsea_POP_GSE208261_18samples_KEGGLIVE373.csv", row.names = FALSE)

cat("Vias testadas:", nrow(fg_df), "\n")
cat("Significativas FDR<0.25:", sum(fg_df$padj < 0.25), "| FDR<0.05:", sum(fg_df$padj < 0.05), "\n\n")

## -----------------------------------------------------------------------
## Compara com o resultado do GSEA caseiro (mesmo ranking, mesmas vias)
## -----------------------------------------------------------------------
caseiro <- read.csv("results/GSEA_POP_GSE208261_18samples_KEGGLIVE373_KEGG.csv")
caseiro$PATH <- sprintf("%05d", as.integer(caseiro$PATH))

comp <- merge(fg_df[, c("pathway","ES","NES","pval","padj")],
              caseiro[, c("PATH","ES","NES","pvalue","p.adjust")],
              by.x = "pathway", by.y = "PATH", suffixes = c("_fgsea","_caseiro"))
comp$Same_direction <- sign(comp$ES_fgsea) == sign(comp$ES_caseiro)
write.csv(comp, "results/Comparacao_fgsea_vs_caseiro_POP.csv", row.names = FALSE)
cat("Vias em comum testadas pelos dois metodos:", nrow(comp), "\n")
cat("Mesma direcao (sinal do ES) nos dois metodos:", sum(comp$Same_direction), "de", nrow(comp), "\n")
cat("Correlacao de Spearman entre os NES dos dois metodos:",
    round(cor(comp$NES_fgsea, comp$NES_caseiro, method = "spearman", use = "complete.obs"), 3), "\n\n")

## -----------------------------------------------------------------------
## Confere as 28 vias compartilhadas (SUI-DOWN ORA x POP) com o fgsea agora
## -----------------------------------------------------------------------
shared_28 <- c("01521","01522","04012","04061","04062","04148","04310","04350","04360",
               "04380","04520","04659","04662","04666","04917","04934","05100","05161",
               "05202","05213","05215","05218","05221","05223","05224","05135","05220","04064")
sub <- fg_df[fg_df$pathway %in% shared_28, c("pathway","ES","NES","pval","padj")]
sub <- sub[order(sub$ES), ]
cat("=== As 28 vias compartilhadas, conferidas no fgsea ===\n")
print(sub)
cat("\nTodas com ES negativo (fgsea)?", all(sub$ES < 0), "-", sum(sub$ES < 0), "de", nrow(sub), "\n")
write.csv(sub, "results/Vias_compartilhadas_28_fgsea_verificacao.csv", row.names = FALSE)

cat("\n=== FIM DO SCRIPT ===\n")
