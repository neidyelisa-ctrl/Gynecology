# =============================================================================
# POP_Y (6) vs Controle_Y (6) - mesmo tecido dos dois lados (parede vaginal
# anterior, segundo os metadados). DEGs -> GSEA preranked (fgsea) -> vias ->
# sobreposicao com SUI (ORA, Wei 2020) -> significancia.
# Mesma metodologia/filtros ja estabelecidos nas duas ultimas analises
# (POP_D vs Controle_Y): rowSums>=10, log2FC>1 & p-bruto<0,05 & FDR<0,05.
# =============================================================================

suppressMessages({ library(DESeq2); library(fgsea) })
set.seed(2024)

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
## PASSO 1 - DEGs: POP_Y (6) vs Controle_Y (6)
## =============================================================================
cat("============================================================\n")
cat("PASSO 1: DEGs POP_Y (6) vs Controle_Y (6)\n")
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
write.csv(res_df, "results/POP_D_vs_Control_Y_v2_fullDEseq2_completo.csv", row.names = FALSE)

deg_pop <- subset(res_df, pvalue < 0.05 & padj < 0.05 & abs(log2FoldChange) > 1)
cat("DEGs (log2FC>1, p-bruto<0.05 E FDR<0.05):", nrow(deg_pop), "\n")
write.csv(deg_pop, "results/POP_D_vs_Control_Y_v2_DEG_sig_v2.csv", row.names = FALSE)
cat("  up em POP_Y:", sum(deg_pop$log2FoldChange > 0), " down:", sum(deg_pop$log2FoldChange < 0), "\n\n")

## =============================================================================
## PASSO 2 - GSEA preranked (fgsea)
## =============================================================================
cat("============================================================\n")
cat("PASSO 2: GSEA preranked (fgsea) - POP_D vs Controle_Y\n")
cat("============================================================\n\n")

ranks <- setNames(res_df$stat, res_df$GeneID)
pop_gsea <- fgsea(pathways = kegg_sets, stats = ranks, minSize = 5, maxSize = 200, eps = 0)
pop_gsea <- as.data.frame(pop_gsea[order(pop_gsea$pval), ])
pop_gsea$leadingEdge <- sapply(pop_gsea$leadingEdge, paste, collapse = "/")
write.csv(pop_gsea, "results/GSEA_fgsea_POP_D_vs_Control_Y_v2_KEGGLIVE373.csv", row.names = FALSE)
pop_sig025 <- subset(pop_gsea, padj < 0.25)
pop_sig005 <- subset(pop_gsea, padj < 0.05)
cat("Vias testadas:", nrow(pop_gsea), "| FDR<0.25:", nrow(pop_sig025), "| FDR<0.05:", nrow(pop_sig005), "\n\n")

## =============================================================================
## PASSO 3 - SUI (Wei 2020) ORA - reaproveitado (ja calculado, mesmo universo)
## =============================================================================
cat("============================================================\n")
cat("PASSO 3: ORA de SUI (Wei 2020) - reaproveitado\n")
cat("============================================================\n\n")

ora_up <- read.csv("results/ORA_SUI_Wei2020_UP_KEGGLIVE373.csv")
ora_up$PATH <- sprintf("%05d", as.integer(ora_up$PATH))
ora_up_sig <- subset(ora_up, p.adjust < 0.05)
ora_down <- read.csv("results/ORA_SUI_Wei2020_DOWN_KEGGLIVE373.csv")
ora_down$PATH <- sprintf("%05d", as.integer(ora_down$PATH))
ora_down_sig <- subset(ora_down, p.adjust < 0.05)
cat("SUI UP significativas:", nrow(ora_up_sig), "| SUI DOWN significativas:", nrow(ora_down_sig), "\n\n")

## =============================================================================
## PASSO 4 - Vias compartilhadas + concordancia + significancia da sobreposicao
## =============================================================================
cat("============================================================\n")
cat("PASSO 4: Vias compartilhadas e significancia\n")
cat("============================================================\n\n")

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
  out
}

shared_up <- report_shared(pop_sig025, ora_up_sig, "POP(FDR<0.25) x SUI-UP(FDR<0.05)", 1)
shared_down <- report_shared(pop_sig025, ora_down_sig, "POP(FDR<0.25) x SUI-DOWN(FDR<0.05)", -1)

if (nrow(shared_up) > 0) { print(shared_up[, c("pathway","Name","ES","Concordante")]); write.csv(shared_up, "results/Vias_compartilhadas_POP_D_Y_v2_vs_SUI_UP.csv", row.names = FALSE) }
cat("\n")
if (nrow(shared_down) > 0) { print(shared_down[, c("pathway","Name","ES","Concordante")]); write.csv(shared_down, "results/Vias_compartilhadas_POP_D_Y_v2_vs_SUI_DOWN.csv", row.names = FALSE) }

n_up <- nrow(shared_up); n_down <- nrow(shared_down)
conc_up <- if (n_up > 0) sum(shared_up$Concordante) else 0
conc_down <- if (n_down > 0) sum(shared_down$Concordante) else 0
cat("\n--- Concordancia de direcao ---\n")
if (n_up > 0) cat("UP:", conc_up, "de", n_up, sprintf("(%.1f%%)\n", 100*conc_up/n_up))
if (n_down > 0) cat("DOWN:", conc_down, "de", n_down, sprintf("(%.1f%%)\n", 100*conc_down/n_down))
if ((n_up + n_down) > 0) cat("COMBINADO:", conc_up + conc_down, "de", n_up + n_down,
    sprintf("(%.1f%%)\n", 100*(conc_up+conc_down)/(n_up+n_down)))

## Teste hipergeometrico na sobreposicao de VIAS (significancia do numero de vias compartilhadas)
test_overlap_pathways <- function(sig_A, sig_B, tested_A, tested_B, tag) {
  pop_testada <- union(tested_A, tested_B)
  N <- length(pop_testada)
  m <- length(intersect(sig_A, pop_testada))
  n <- N - m
  k <- length(intersect(sig_B, pop_testada))
  x <- length(intersect(intersect(sig_A, pop_testada), intersect(sig_B, pop_testada)))
  pv <- phyper(x - 1, m, n, k, lower.tail = FALSE)
  cat(tag, "- N:", N, "m(POP):", m, "k(SUI):", k, "obs:", x,
      "esperado:", round(m*k/N,2), "p-valor:", format(pv, digits=4), "\n")
  data.frame(N=N, m=m, k=k, obs=x, esperado=round(m*k/N,2), pvalue=pv)
}

cat("\n--- Significancia da sobreposicao de vias (hipergeometrico) ---\n")
h1 <- test_overlap_pathways(pop_sig025$pathway, ora_up_sig$PATH, pop_gsea$pathway, ora_up$PATH, "POP(FDR0.25) x SUI-UP")
h2 <- test_overlap_pathways(pop_sig025$pathway, ora_down_sig$PATH, pop_gsea$pathway, ora_down$PATH, "POP(FDR0.25) x SUI-DOWN")
h3 <- test_overlap_pathways(pop_sig005$pathway, ora_up_sig$PATH, pop_gsea$pathway, ora_up$PATH, "POP(FDR0.05) x SUI-UP")
h4 <- test_overlap_pathways(pop_sig005$pathway, ora_down_sig$PATH, pop_gsea$pathway, ora_down$PATH, "POP(FDR0.05) x SUI-DOWN")

resumo_hiper <- rbind(cbind(comparacao="POP_FDR025_x_SUI_UP", h1), cbind(comparacao="POP_FDR025_x_SUI_DOWN", h2),
                       cbind(comparacao="POP_FDR005_x_SUI_UP", h3), cbind(comparacao="POP_FDR005_x_SUI_DOWN", h4))
write.csv(resumo_hiper, "results/Teste_hipergeometrico_vias_POP_D_Y_v2_vs_SUI.csv", row.names = FALSE)

cat("\n=== FIM DO SCRIPT ===\n")
