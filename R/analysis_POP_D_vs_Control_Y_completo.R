# =============================================================================
# Pedido da usuaria, passo a passo:
#  1) DEGs: POP_D (6 amostras) vs Controle_Y (6 amostras) - GSE208261.
#     Limiar: log2FC>1 E p-valor BRUTO<0,05 E FDR(padj)<0,05 (os tres juntos -
#     nota: FDR<0,05 ja implica p-bruto<0,05 matematicamente, BH so aumenta
#     p-valores nunca diminui - entao a condicao de p-bruto e redundante aqui,
#     mas aplico as duas mesmo assim, como pedido).
#     Filtro de baixa contagem: rowSums(contagens)>=10 (mesma convencao usada
#     nas ultimas analises desta sessao, ja que nao foi especificado outro).
#  2) GSEA preranked (fgsea, ja instalado/verificado) nessas 6+6 amostras,
#     vias KEGG ao vivo (373 vias).
#  3) Tabela de Wei 2020 (SUI) - ORA (ja estabelecido), up e down separados.
#  4) Vias compartilhadas entre GSEA(POP D-vs-Y) e ORA(SUI), concordancia de
#     direcao e nomes das vias.
#  5) Interseccao de GENES (nao vias) entre os DEGs de POP e os genes de SUI
#     (Wei 2020), indice de Jaccard, e teste hipergeometrico da sobreposicao
#     de genes.
# =============================================================================

suppressMessages({ library(DESeq2); library(fgsea) })
set.seed(2024)

## -----------------------------------------------------------------------
## 0) KEGG (ao vivo, 373 vias) - mesma fonte ja usada
## -----------------------------------------------------------------------
kegg_map <- read.csv("data/KEGG_gene_pathway_mapping_LIVE.csv")
kegg_map$ENTREZID <- as.character(kegg_map$ENTREZID)
kegg_map$PATH <- sprintf("%05d", as.integer(kegg_map$PATH))
kegg_sets <- split(kegg_map$ENTREZID, kegg_map$PATH)
kegg_universe <- unique(kegg_map$ENTREZID)

run_ora <- function(hit_genes, universe_genes, gene_sets, min_gs = 2) {
  hit_genes <- unique(intersect(hit_genes, universe_genes))
  universe_genes <- unique(universe_genes)
  N <- length(universe_genes); n <- length(hit_genes)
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

## =============================================================================
## PASSO 1 - DEGs: POP_D (6) vs Controle_Y (6)
## =============================================================================
cat("============================================================\n")
cat("PASSO 1: DEGs POP_D (6) vs Controle_Y (6)\n")
cat("============================================================\n\n")

pop_counts_all <- read.delim("data/GSE208261_raw_counts_GRCh38.p13_NCBI.tsv", row.names = 1, check.names = FALSE)
pop_counts_all <- round(as.matrix(pop_counts_all)); mode(pop_counts_all) <- "integer"

sample_labels <- c(
  GSM6339917 = "Control_Y1", GSM6339918 = "Control_Y2", GSM6339919 = "Control_Y3",
  GSM6339920 = "Control_Y4", GSM6339921 = "Control_Y5", GSM6339922 = "Control_Y6",
  GSM6339923 = "POP_D1", GSM6339924 = "POP_D2", GSM6339925 = "POP_D3",
  GSM6339926 = "POP_D4", GSM6339927 = "POP_D5", GSM6339928 = "POP_D6"
)
pop_counts <- pop_counts_all[, names(sample_labels)]
label <- sample_labels[colnames(pop_counts)]
condition <- factor(ifelse(grepl("^POP", label), "POP", "Control"), levels = c("Control", "POP"))
cat("Amostras (12): "); print(table(condition))

keep_pop <- rowSums(pop_counts) >= 10
counts_f <- pop_counts[keep_pop, ]
cat("Genes retidos (rowSums>=10):", nrow(counts_f), "de", nrow(pop_counts), "\n\n")

coldata <- data.frame(row.names = colnames(counts_f), condition = condition)
dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = coldata, design = ~condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "POP", "Control"), alpha = 0.05)
res_df <- as.data.frame(res)
res_df$GeneID <- rownames(res_df)
res_df <- res_df[!is.na(res_df$stat), ]
write.csv(res_df, "results/POP_D_vs_Control_Y_DESeq2_completo.csv", row.names = FALSE)

deg_pop <- subset(res_df, log2FoldChange > 1 | log2FoldChange < -1)
deg_pop <- subset(deg_pop, pvalue < 0.05 & padj < 0.05 & abs(log2FoldChange) > 1)
cat("DEGs (log2FC>1, p-bruto<0.05 E FDR<0.05):", nrow(deg_pop), "\n")
write.csv(deg_pop, "results/POP_D_vs_Control_Y_DEG_sig.csv", row.names = FALSE)
cat("  up em POP_D:", sum(deg_pop$log2FoldChange > 0), " down:", sum(deg_pop$log2FoldChange < 0), "\n\n")

## =============================================================================
## PASSO 2 - GSEA preranked (fgsea) nessas 6+6 amostras
## =============================================================================
cat("============================================================\n")
cat("PASSO 2: GSEA preranked (fgsea) - POP_D vs Controle_Y\n")
cat("============================================================\n\n")

ranks <- setNames(res_df$stat, res_df$GeneID)
pop_gsea <- fgsea(pathways = kegg_sets, stats = ranks, minSize = 5, maxSize = 200, eps = 0)
pop_gsea <- as.data.frame(pop_gsea[order(pop_gsea$pval), ])
pop_gsea$leadingEdge <- sapply(pop_gsea$leadingEdge, paste, collapse = "/")
write.csv(pop_gsea, "results/GSEA_fgsea_POP_D_vs_Control_Y_KEGGLIVE373.csv", row.names = FALSE)
pop_sig025 <- subset(pop_gsea, padj < 0.25)
pop_sig005 <- subset(pop_gsea, padj < 0.05)
cat("Vias testadas:", nrow(pop_gsea), "| FDR<0.25:", nrow(pop_sig025), "| FDR<0.05:", nrow(pop_sig005), "\n\n")

## =============================================================================
## PASSO 3 - SUI (Wei 2020) - ORA, up e down
## =============================================================================
cat("============================================================\n")
cat("PASSO 3: ORA de SUI (Wei 2020), up e down\n")
cat("============================================================\n\n")

sui_tab <- read.csv("results/SUI_43032_2020_144_combined_deduplicated.csv")
sui_tab$EntrezID <- as.character(sui_tab$EntrezID)
sui_up <- subset(sui_tab, Regulation == "up")
sui_down <- subset(sui_tab, Regulation == "down")

ora_up <- run_ora(sui_up$EntrezID, kegg_universe, kegg_sets)
ora_up_sig <- subset(ora_up, p.adjust < 0.05)
write.csv(ora_up, "results/ORA_SUI_Wei2020_UP_vs_POP_D_Y.csv", row.names = FALSE)
cat("SUI UP - significativas FDR<0.05:", nrow(ora_up_sig), "de", nrow(ora_up), "\n")

ora_down <- run_ora(sui_down$EntrezID, kegg_universe, kegg_sets)
ora_down_sig <- subset(ora_down, p.adjust < 0.05)
write.csv(ora_down, "results/ORA_SUI_Wei2020_DOWN_vs_POP_D_Y.csv", row.names = FALSE)
cat("SUI DOWN - significativas FDR<0.05:", nrow(ora_down_sig), "de", nrow(ora_down), "\n\n")

## =============================================================================
## PASSO 4 - Vias compartilhadas + concordancia de direcao
## =============================================================================
cat("============================================================\n")
cat("PASSO 4: Vias compartilhadas (GSEA POP D-vs-Y x ORA SUI)\n")
cat("============================================================\n\n")

names_df <- read.csv("results/KEGG_pathway_names_confirmed_live.csv")
names_df$PATH <- sprintf("%05d", as.integer(names_df$PATH))

report_shared <- function(pop_sig, sui_sig, tag) {
  common <- intersect(pop_sig$pathway, sui_sig$PATH)
  cat(tag, "- POP sig:", nrow(pop_sig), "| SUI sig:", nrow(sui_sig), "| Compartilhadas:", length(common), "\n")
  if (length(common) == 0) return(data.frame())
  out <- merge(pop_sig[pop_sig$pathway %in% common, c("pathway","ES","NES","padj")],
               sui_sig[sui_sig$PATH %in% common, c("PATH","Count","pvalue","p.adjust")],
               by.x = "pathway", by.y = "PATH")
  out <- merge(out, names_df, by.x = "pathway", by.y = "PATH", all.x = TRUE)
  out
}

shared_up <- report_shared(pop_sig025, ora_up_sig, "POP(FDR<0.25) x SUI-UP(FDR<0.05)")
shared_down <- report_shared(pop_sig025, ora_down_sig, "POP(FDR<0.25) x SUI-DOWN(FDR<0.05)")

if (nrow(shared_up) > 0) { print(shared_up[, c("pathway","Name","ES")]); write.csv(shared_up, "results/Vias_compartilhadas_POP_D_Y_vs_SUI_UP.csv", row.names = FALSE) }
if (nrow(shared_down) > 0) { print(shared_down[, c("pathway","Name","ES")]); write.csv(shared_down, "results/Vias_compartilhadas_POP_D_Y_vs_SUI_DOWN.csv", row.names = FALSE) }

concord <- function(shared_df, sui_down_side) {
  if (nrow(shared_df) == 0) return(NULL)
  expected_sign <- if (sui_down_side) -1 else 1
  shared_df$Concordante <- sign(shared_df$ES) == expected_sign
  shared_df
}
shared_up2 <- concord(shared_up, FALSE)
shared_down2 <- concord(shared_down, TRUE)

cat("\n--- Concordancia de direcao ---\n")
if (!is.null(shared_up2)) cat("UP: ", sum(shared_up2$Concordante), "de", nrow(shared_up2),
    sprintf("(%.1f%%)\n", 100*sum(shared_up2$Concordante)/nrow(shared_up2)))
if (!is.null(shared_down2)) cat("DOWN: ", sum(shared_down2$Concordante), "de", nrow(shared_down2),
    sprintf("(%.1f%%)\n", 100*sum(shared_down2$Concordante)/nrow(shared_down2)))

## =============================================================================
## PASSO 5 - Interseccao de GENES (POP DEGs x SUI Wei2020), Jaccard, hipergeometrico
## =============================================================================
cat("\n============================================================\n")
cat("PASSO 5: Interseccao de genes POP x SUI, Jaccard, hipergeometrico\n")
cat("============================================================\n\n")

pop_deg_genes <- unique(deg_pop$GeneID)
sui_genes <- unique(sui_tab$EntrezID)

inter_genes <- intersect(pop_deg_genes, sui_genes)
union_genes <- union(pop_deg_genes, sui_genes)
jaccard <- length(inter_genes) / length(union_genes)

cat("DEGs de POP (D vs Controle Y):", length(pop_deg_genes), "\n")
cat("Genes de SUI (Wei 2020, up+down):", length(sui_genes), "\n")
cat("Genes em comum (interseccao):", length(inter_genes), "\n")
cat("Uniao:", length(union_genes), "\n")
cat("Indice de Jaccard:", round(jaccard, 4), "\n\n")

## Universo para o teste hipergeometrico: genes testados em ambos os lados -
## usa o universo testado de POP (res_df, pos-filtro) como fundo, restrito
## aos genes que tambem tem chance de aparecer no SUI (i.e. o universo KEGG
## nao se aplica aqui - universo = genes testados no POP, ja que e o unico
## lado com background completo disponivel).
universo_teste <- unique(res_df$GeneID)
sui_genes_no_universo <- intersect(sui_genes, universo_teste)
pop_deg_no_universo <- intersect(pop_deg_genes, universo_teste)
inter_no_universo <- intersect(pop_deg_no_universo, sui_genes_no_universo)

N <- length(universo_teste)
M <- length(sui_genes_no_universo)   # genes de SUI presentes no universo testado do POP
n <- length(pop_deg_no_universo)     # DEGs de POP
k <- length(inter_no_universo)       # sobreposicao observada

pval_hiper <- phyper(k - 1, M, N - M, n, lower.tail = FALSE)

cat("--- Teste hipergeometrico (genes) ---\n")
cat("Universo (genes testados no POP, pos-filtro):", N, "\n")
cat("Genes de SUI presentes no universo:", M, "\n")
cat("DEGs de POP presentes no universo:", n, "\n")
cat("Sobreposicao observada:", k, "\n")
cat("Esperado por acaso (M*n/N):", round(M * n / N, 2), "\n")
cat("p-valor hipergeometrico:", format(pval_hiper, digits = 4), "\n\n")

genes_compartilhados_df <- data.frame(EntrezID = inter_genes)
write.csv(genes_compartilhados_df, "results/Genes_compartilhados_POP_D_Y_vs_SUI.csv", row.names = FALSE)

resumo <- data.frame(
  DEGs_POP = length(pop_deg_genes), Genes_SUI = length(sui_genes),
  Interseccao = length(inter_genes), Uniao = length(union_genes), Jaccard = jaccard,
  Universo_teste_hiper = N, M_SUI_no_universo = M, n_DEG_POP_no_universo = n,
  k_sobreposicao = k, pvalue_hipergeometrico = pval_hiper
)
write.csv(resumo, "results/Resumo_interseccao_genes_POP_D_Y_vs_SUI.csv", row.names = FALSE)

cat("=== FIM DO SCRIPT ===\n")
