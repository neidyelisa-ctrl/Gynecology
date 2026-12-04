# =============================================================================
# Tarefa completa pedida pela usuaria (instrucoes literais, passo a passo):
#  1) DEGs de POP usando SO as 18 amostras de parede vaginal anterior
#     (12 POP + 6 Controle), ignorando as 6 de ligamento uterossacral.
#     Filtro de baixa contagem: rowSums(counts) >= 10 (convencao padrao do
#     proprio vignette do DESeq2 quando nao se especifica um numero minimo
#     de amostras - interpretacao do pedido "contagens >= 10", diferente do
#     filtro mais conservador usado nas analises anteriores desta sessao,
#     que exigia >=10 em pelo menos metade das amostras).
#     Limiar: log2FC>1 E padj<0,05. Se isso der ZERO genes, usa p-valor
#     BRUTO (nao ajustado) <0,05 em vez do ajustado (fallback explicito
#     pedido pela usuaria).
#  2) Tabela de Wei et al. 2020 (genes up/down de SUI, ja fornecida e
#     processada antes nesta sessao como "43032_2020_144" - CONFIRMADO
#     arquivo identico byte-a-byte ao reenviado agora como
#     "Wei2020_TableS2_mRNA.xls"; reaproveita a lista ja deduplicada por
#     EntrezID, sem reprocessar do zero).
#  3) ORA (teste hipergeometrico gene-a-via) nos genes de SUI (Wei 2020),
#     universo = genes com pelo menos 1 anotacao KEGG no arquivo de vias da
#     propria usuaria (nao ha background completo do array de Wei 2020
#     disponivel - mesma limitacao ja registrada antes neste projeto).
#     FDR<0,05.
#  4) GSEA real (fenotipo permutado) nos DEGs/ranking de POP (18 amostras).
#     FDR<0,25 E FDR<0,05 (os dois reportados).
#  5) Sobreposicao de vias entre ORA(SUI) e GSEA(POP).
#  6) Teste hipergeometrico na PROPRIA sobreposicao de vias (nao de genes):
#     quao significativa e essa sobreposicao, tratando "vias testaveis" como
#     a populacao e "vias significativas de cada metodo" como os dois
#     grupos sendo comparados - mesmo racional do teste hipergeometrico
#     gene-a-via, so que um nivel acima (via-a-via).
# =============================================================================

suppressMessages(library(DESeq2))
set.seed(2024)

## -----------------------------------------------------------------------
## 0) KEGG gene sets da usuaria (mesma fonte ja usada nas analises anteriores)
## -----------------------------------------------------------------------
kegg_map <- read.csv("data/KEGG_gene_pathway_mapping_usuaria.csv")
kegg_map$ENTREZID <- as.character(kegg_map$ENTREZID)
kegg_map$PATH <- sprintf("%05d", as.integer(kegg_map$PATH))
kegg_sets <- split(kegg_map$ENTREZID, kegg_map$PATH)
kegg_universe <- unique(kegg_map$ENTREZID)
cat("KEGG pathway definitions (arquivo da usuaria):", length(kegg_sets), "vias\n")
cat("Universo de genes com >=1 anotacao KEGG:", length(kegg_universe), "genes\n\n")

## =============================================================================
## PASSO 1 - DEGs de POP, 18 amostras de parede vaginal anterior
## =============================================================================
cat("============================================================\n")
cat("PASSO 1: DEGs de POP (18 amostras, parede vaginal anterior)\n")
cat("============================================================\n\n")

pop_counts_all <- read.delim("data/GSE208261_raw_counts_GRCh38.p13_NCBI.tsv", row.names = 1, check.names = FALSE)
pop_counts_all <- round(as.matrix(pop_counts_all)); mode(pop_counts_all) <- "integer"

sample_labels <- c(
  GSM6339917 = "Control_Y1", GSM6339918 = "Control_Y2", GSM6339919 = "Control_Y3",
  GSM6339920 = "Control_Y4", GSM6339921 = "Control_Y5", GSM6339922 = "Control_Y6",
  GSM6339923 = "POP_D1", GSM6339924 = "POP_D2", GSM6339925 = "POP_D3",
  GSM6339926 = "POP_D4", GSM6339927 = "POP_D5", GSM6339928 = "POP_D6",
  GSM6339929 = "POP_Y1", GSM6339930 = "POP_Y2", GSM6339931 = "POP_Y3",
  GSM6339932 = "POP_Y4", GSM6339933 = "POP_Y5", GSM6339934 = "POP_Y6"
)
pop_counts <- pop_counts_all[, names(sample_labels)]
label <- sample_labels[colnames(pop_counts)]
condition <- factor(ifelse(grepl("^POP", label), "POP", "Control"), levels = c("Control", "POP"))
cat("Amostras (18): "); print(table(condition))

keep_pop <- rowSums(pop_counts) >= 10
counts_f <- pop_counts[keep_pop, ]
cat("Filtro de baixa contagem (rowSums>=10): genes retidos", nrow(counts_f), "de", nrow(pop_counts), "\n\n")

coldata <- data.frame(row.names = colnames(counts_f), condition = condition)
dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = coldata, design = ~condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "POP", "Control"), alpha = 0.05)
res_df <- as.data.frame(res)
res_df$GeneID <- rownames(res_df)
res_df <- res_df[!is.na(res_df$stat), ]
write.csv(res_df, "results/POP_GSE208261_18samples_rowSums10_DESeq2_completo.csv", row.names = FALSE)

deg_padj <- subset(res_df, padj < 0.05 & abs(log2FoldChange) > 1)
cat("DEGs com padj<0.05 & |log2FC|>1:", nrow(deg_padj), "\n")

if (nrow(deg_padj) == 0) {
  cat("ZERO DEGs com padj ajustado -> aplicando fallback: p-valor BRUTO<0.05 & |log2FC|>1 (pedido explicito da usuaria)\n")
  deg_final <- subset(res_df, pvalue < 0.05 & abs(log2FoldChange) > 1)
  limiar_usado <- "pvalue_bruto<0.05"
} else {
  deg_final <- deg_padj
  limiar_usado <- "padj<0.05"
}
cat("DEGs finais (", limiar_usado, ", |log2FC|>1): ", nrow(deg_final), "\n\n", sep = "")
write.csv(deg_final, "results/POP_GSE208261_18samples_rowSums10_DEG_sig.csv", row.names = FALSE)

## =============================================================================
## PASSO 2 - Genes de SUI (Wei et al. 2020) - reaproveita lista ja deduplicada
## =============================================================================
cat("============================================================\n")
cat("PASSO 2: Genes de SUI (Wei et al. 2020)\n")
cat("============================================================\n\n")

sui_tab <- read.csv("results/SUI_43032_2020_144_combined_deduplicated.csv")
sui_tab$EntrezID <- as.character(sui_tab$EntrezID)
cat("Genes de SUI (Wei 2020), ja deduplicados por EntrezID:", nrow(sui_tab), "(",
    sum(sui_tab$Regulation == "up"), "up,", sum(sui_tab$Regulation == "down"), "down)\n\n")

## =============================================================================
## PASSO 3 - ORA (teste hipergeometrico) nos genes de SUI
## =============================================================================
cat("============================================================\n")
cat("PASSO 3: ORA (hipergeometrico) - vias de SUI\n")
cat("============================================================\n\n")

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

sui_ora <- run_ora(sui_tab$EntrezID, kegg_universe, kegg_sets)
write.csv(sui_ora, "results/ORA_SUI_Wei2020_KEGG.csv", row.names = FALSE)
sui_ora_sig <- subset(sui_ora, p.adjust < 0.05)
cat("SUI ORA - vias significativas a FDR<0.05:", nrow(sui_ora_sig), "de", nrow(sui_ora), "testadas\n\n")

## =============================================================================
## PASSO 4 - GSEA real (fenotipo permutado) de POP, 18 amostras
## =============================================================================
cat("============================================================\n")
cat("PASSO 4: GSEA real - vias de POP (18 amostras)\n")
cat("============================================================\n\n")

calc_es <- function(hit_idx, scores_abs, N) {
  Nh <- length(hit_idx); Nm <- N - Nh
  if (Nm <= 0 || Nh == 0) return(NA)
  sum_hit <- sum(scores_abs[hit_idx])
  step <- rep(-1 / Nm, N)
  step[hit_idx] <- scores_abs[hit_idx] / sum_hit
  running <- cumsum(step)
  running[which.max(abs(running))]
}

fast_welch_t <- function(logmat, group) {
  lv <- levels(group)
  g1 <- logmat[, group == lv[1], drop = FALSE]
  g2 <- logmat[, group == lv[2], drop = FALSE]
  n1 <- ncol(g1); n2 <- ncol(g2)
  m1 <- rowMeans(g1); m2 <- rowMeans(g2)
  v1 <- rowSums((g1 - m1)^2) / (n1 - 1)
  v2 <- rowSums((g2 - m2)^2) / (n2 - 1)
  se <- sqrt(v1 / n1 + v2 / n2)
  (m2 - m1) / se
}

run_gsea_real <- function(gene_ids, observed_stat, logmat, group, gene_sets,
                           min_gs = 5, max_gs = 200, n_perm = 500) {
  N <- length(gene_ids)
  ord <- order(-observed_stat)
  ranked_ids <- gene_ids[ord]
  ranked_scores <- observed_stat[ord]
  scores_abs <- abs(ranked_scores)

  hit_idx_list <- lapply(gene_sets, function(g) which(ranked_ids %in% g))
  keep <- sapply(hit_idx_list, length) >= min_gs & sapply(hit_idx_list, length) <= max_gs
  hit_idx_list <- hit_idx_list[keep]
  cat("  Vias testaveis (", min_gs, "-", max_gs, " membros presentes):", length(hit_idx_list), "\n", sep = "")
  if (length(hit_idx_list) == 0) return(NULL)

  es_obs <- sapply(hit_idx_list, calc_es, scores_abs = scores_abs, N = N)
  gene_sets_ids <- lapply(hit_idx_list, function(idx) ranked_ids[idx])

  perm_mat <- matrix(NA_real_, nrow = n_perm, ncol = length(hit_idx_list))
  rownames_logmat <- rownames(logmat)
  for (i in seq_len(n_perm)) {
    perm_group <- sample(group)
    t_perm <- fast_welch_t(logmat, perm_group)
    names(t_perm) <- rownames_logmat
    t_perm <- t_perm[ranked_ids]
    rank_of_gene <- rank(-t_perm, ties.method = "first")
    scores_abs_sorted <- sort(abs(t_perm), decreasing = TRUE)
    for (j in seq_along(gene_sets_ids)) {
      hidx <- rank_of_gene[as.character(gene_sets_ids[[j]])]
      if (length(hidx) > 0 && !any(is.na(hidx))) {
        perm_mat[i, j] <- calc_es(hidx, scores_abs_sorted, N)
      }
    }
  }

  pval <- numeric(length(hit_idx_list)); nes <- numeric(length(hit_idx_list))
  for (j in seq_along(hit_idx_list)) {
    pe <- perm_mat[, j]; pe <- pe[!is.na(pe)]
    if (length(pe) == 0) { pval[j] <- NA; nes[j] <- NA; next }
    if (es_obs[j] >= 0) {
      pval[j] <- (sum(pe >= es_obs[j]) + 1) / (length(pe) + 1)
      base <- mean(pe[pe >= 0]); if (is.nan(base) || base == 0) base <- NA
    } else {
      pval[j] <- (sum(pe <= es_obs[j]) + 1) / (length(pe) + 1)
      base <- mean(abs(pe[pe < 0])); if (is.nan(base) || base == 0) base <- NA
    }
    nes[j] <- es_obs[j] / base
  }

  leading_edge <- sapply(hit_idx_list, function(idx) paste(ranked_ids[idx], collapse = "/"))
  res <- data.frame(PATH = names(hit_idx_list), Nh = sapply(hit_idx_list, length),
                     ES = es_obs, NES = nes, pvalue = pval, leadingEdge = leading_edge)
  res$p.adjust <- p.adjust(res$pvalue, "BH")
  res[order(res$pvalue), ]
}

sf_pop <- estimateSizeFactorsForMatrix(counts_f)
pop_logmat <- log2(sweep(counts_f, 2, sf_pop, "/") + 1)
pop_logmat <- pop_logmat[res_df$GeneID, ]
stopifnot(identical(rownames(pop_logmat), res_df$GeneID))

pop_gsea <- run_gsea_real(
  gene_ids = res_df$GeneID, observed_stat = res_df$stat,
  logmat = pop_logmat, group = condition, gene_sets = kegg_sets
)
write.csv(pop_gsea, "results/GSEA_POP_GSE208261_18samples_rowSums10_KEGG.csv", row.names = FALSE)
pop_gsea_sig025 <- subset(pop_gsea, p.adjust < 0.25)
pop_gsea_sig005 <- subset(pop_gsea, p.adjust < 0.05)
cat("POP GSEA - significativas FDR<0.25:", nrow(pop_gsea_sig025),
    "| FDR<0.05:", nrow(pop_gsea_sig005), "de", nrow(pop_gsea), "testadas\n\n")

## =============================================================================
## PASSO 5 - Sobreposicao de vias: ORA(SUI, FDR<0.05) x GSEA(POP, FDR<0.25 e FDR<0.05)
## =============================================================================
cat("============================================================\n")
cat("PASSO 5: Sobreposicao de vias ORA(SUI) x GSEA(POP)\n")
cat("============================================================\n\n")

overlap_025 <- intersect(sui_ora_sig$PATH, pop_gsea_sig025$PATH)
overlap_005 <- intersect(sui_ora_sig$PATH, pop_gsea_sig005$PATH)
cat("SUI ORA significativas (FDR<0.05):", nrow(sui_ora_sig), "\n")
cat("POP GSEA significativas (FDR<0.25):", nrow(pop_gsea_sig025), "| sobreposicao:", length(overlap_025), "\n")
cat("POP GSEA significativas (FDR<0.05):", nrow(pop_gsea_sig005), "| sobreposicao:", length(overlap_005), "\n\n")

if (length(overlap_025) > 0) {
  out025 <- merge(sui_ora_sig[sui_ora_sig$PATH %in% overlap_025, c("PATH","Count","pvalue","p.adjust")],
                   pop_gsea_sig025[pop_gsea_sig025$PATH %in% overlap_025, c("PATH","Nh","ES","NES","pvalue","p.adjust")],
                   by = "PATH", suffixes = c("_SUI_ORA","_POP_GSEA"))
  write.csv(out025, "results/Overlap_ORA_SUI_vs_GSEA_POP_FDR025.csv", row.names = FALSE)
  print(out025)
}
cat("\n")
if (length(overlap_005) > 0) {
  out005 <- merge(sui_ora_sig[sui_ora_sig$PATH %in% overlap_005, c("PATH","Count","pvalue","p.adjust")],
                   pop_gsea_sig005[pop_gsea_sig005$PATH %in% overlap_005, c("PATH","Nh","ES","NES","pvalue","p.adjust")],
                   by = "PATH", suffixes = c("_SUI_ORA","_POP_GSEA"))
  write.csv(out005, "results/Overlap_ORA_SUI_vs_GSEA_POP_FDR005.csv", row.names = FALSE)
  print(out005)
}

## =============================================================================
## PASSO 6 - Teste hipergeometrico NA PROPRIA sobreposicao de vias
##   (populacao = vias testadas em comum pelos dois metodos; grupo 1 = vias
##   significativas do POP GSEA; grupo 2 = vias significativas do SUI ORA;
##   sucesso observado = sobreposicao)
## =============================================================================
cat("\n============================================================\n")
cat("PASSO 6: Teste hipergeometrico da sobreposicao de VIAS (nao de genes)\n")
cat("============================================================\n\n")

test_overlap_pathways <- function(sig_A, sig_B, tested_A, tested_B, tag) {
  pop_testada <- union(tested_A, tested_B)   # populacao: vias testaveis por pelo menos 1 metodo
  N <- length(pop_testada)
  m <- length(intersect(sig_A, pop_testada))  # vias significativas do metodo A (POP GSEA)
  n <- N - m
  k <- length(intersect(sig_B, pop_testada))  # vias significativas do metodo B (SUI ORA)
  x <- length(intersect(intersect(sig_A, pop_testada), intersect(sig_B, pop_testada)))
  pv <- phyper(x - 1, m, n, k, lower.tail = FALSE)
  cat(tag, "\n")
  cat("  Populacao (vias testadas por >=1 metodo):", N, "\n")
  cat("  Vias sig. POP GSEA:", m, " | Vias sig. SUI ORA:", k, " | Sobreposicao observada:", x, "\n")
  cat("  Esperado por acaso (m*k/N):", round(m * k / N, 2), "\n")
  cat("  p-valor hipergeometrico (sobreposicao >= observada por acaso):", format(pv, digits = 4), "\n\n")
  list(N = N, m = m, k = k, x = x, pvalue = pv)
}

pop_tested_paths <- pop_gsea$PATH
sui_tested_paths <- sui_ora$PATH

test1 <- test_overlap_pathways(pop_gsea_sig025$PATH, sui_ora_sig$PATH, pop_tested_paths, sui_tested_paths,
                                 "=== POP GSEA (FDR<0.25) x SUI ORA (FDR<0.05) ===")
test2 <- test_overlap_pathways(pop_gsea_sig005$PATH, sui_ora_sig$PATH, pop_tested_paths, sui_tested_paths,
                                 "=== POP GSEA (FDR<0.05) x SUI ORA (FDR<0.05) ===")

summary_df <- data.frame(
  comparacao = c("POP_GSEA_FDR025_x_SUI_ORA_FDR005", "POP_GSEA_FDR005_x_SUI_ORA_FDR005"),
  N_populacao = c(test1$N, test2$N), vias_sig_POP = c(test1$m, test2$m),
  vias_sig_SUI = c(test1$k, test2$k), sobreposicao = c(test1$x, test2$x),
  pvalue_hipergeometrico = c(test1$pvalue, test2$pvalue)
)
write.csv(summary_df, "results/Teste_hipergeometrico_sobreposicao_vias_POP_SUI.csv", row.names = FALSE)

cat("=== FIM DO SCRIPT ===\n")
