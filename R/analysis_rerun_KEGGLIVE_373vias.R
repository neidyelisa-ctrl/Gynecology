# =============================================================================
# Reexecucao de toda a pipeline (GSEA do POP, ORA do SUI up/down, sobreposicao,
# teste hipergeometrico) usando o mapeamento KEGG ATUAL (baixado ao vivo pela
# usuaria direto da API do KEGG: data/KEGG_gene_pathway_mapping_LIVE.csv,
# 373 vias humanas, 9.498 genes, 40.087 associacoes) em vez do mapeamento
# desatualizado usado antes (229 vias, derivado de org.Hs.eg.db/pacote antigo).
# Reaproveita os mesmos dados de entrada (contagens POP, tabela SUI Wei 2020)
# e os mesmos metodos ja estabelecidos - so troca a fonte das vias KEGG.
# =============================================================================

suppressMessages(library(DESeq2))
set.seed(2024)

## -----------------------------------------------------------------------
## 0) KEGG gene sets - AGORA da fonte ao vivo/atualizada
## -----------------------------------------------------------------------
kegg_map <- read.csv("data/KEGG_gene_pathway_mapping_LIVE.csv")
kegg_map$ENTREZID <- as.character(kegg_map$ENTREZID)
kegg_map$PATH <- sprintf("%05d", as.integer(kegg_map$PATH))
kegg_sets <- split(kegg_map$ENTREZID, kegg_map$PATH)
kegg_universe <- unique(kegg_map$ENTREZID)
cat("KEGG (AO VIVO): ", length(kegg_sets), "vias, ", length(kegg_universe), "genes no universo\n\n")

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
      if (length(hidx) > 0 && !any(is.na(hidx))) perm_mat[i, j] <- calc_es(hidx, scores_abs_sorted, N)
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

## =============================================================================
## PASSO 1 - DEGs/ranking de POP (18 amostras, rowSums>=10) - reusa contagens
## =============================================================================
cat("============================================================\n")
cat("PASSO 1: POP (18 amostras) com KEGG atualizado\n")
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

keep_pop <- rowSums(pop_counts) >= 10
counts_f <- pop_counts[keep_pop, ]
cat("Genes retidos (rowSums>=10):", nrow(counts_f), "de", nrow(pop_counts), "\n")

coldata <- data.frame(row.names = colnames(counts_f), condition = condition)
dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = coldata, design = ~condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "POP", "Control"), alpha = 0.05)
res_df <- as.data.frame(res)
res_df$GeneID <- rownames(res_df)
res_df <- res_df[!is.na(res_df$stat), ]

sf_pop <- estimateSizeFactorsForMatrix(counts_f)
pop_logmat <- log2(sweep(counts_f, 2, sf_pop, "/") + 1)
pop_logmat <- pop_logmat[res_df$GeneID, ]

pop_gsea <- run_gsea_real(res_df$GeneID, res_df$stat, pop_logmat, condition, kegg_sets)
write.csv(pop_gsea, "results/GSEA_POP_GSE208261_18samples_KEGGLIVE373_KEGG.csv", row.names = FALSE)
pop_sig025 <- subset(pop_gsea, p.adjust < 0.25)
pop_sig005 <- subset(pop_gsea, p.adjust < 0.05)
cat("POP GSEA - FDR<0.25:", nrow(pop_sig025), "| FDR<0.05:", nrow(pop_sig005), "de", nrow(pop_gsea), "\n\n")

## =============================================================================
## PASSO 2/3 - ORA de SUI (Wei 2020), up e down separados
## =============================================================================
cat("============================================================\n")
cat("PASSO 2/3: ORA de SUI (up/down) com KEGG atualizado\n")
cat("============================================================\n\n")

sui_tab <- read.csv("results/SUI_43032_2020_144_combined_deduplicated.csv")
sui_tab$EntrezID <- as.character(sui_tab$EntrezID)
sui_up <- subset(sui_tab, Regulation == "up")
sui_down <- subset(sui_tab, Regulation == "down")

cat("=== ORA - SUI UP ===\n")
ora_up <- run_ora(sui_up$EntrezID, kegg_universe, kegg_sets)
ora_up_sig <- subset(ora_up, p.adjust < 0.05)
cat("Significativas FDR<0.05:", nrow(ora_up_sig), "de", nrow(ora_up), "\n")
write.csv(ora_up, "results/ORA_SUI_Wei2020_UP_KEGGLIVE373.csv", row.names = FALSE)
print(head(ora_up_sig[, c("PATH","Count","M","pvalue","p.adjust")], 20))

cat("\n=== ORA - SUI DOWN ===\n")
ora_down <- run_ora(sui_down$EntrezID, kegg_universe, kegg_sets)
ora_down_sig <- subset(ora_down, p.adjust < 0.05)
cat("Significativas FDR<0.05:", nrow(ora_down_sig), "de", nrow(ora_down), "\n")
write.csv(ora_down, "results/ORA_SUI_Wei2020_DOWN_KEGGLIVE373.csv", row.names = FALSE)
print(head(ora_down_sig[, c("PATH","Count","M","pvalue","p.adjust")], 20))

## =============================================================================
## PASSO 4 - Sobreposicao + teste hipergeometrico
## =============================================================================
cat("\n============================================================\n")
cat("PASSO 4: Sobreposicao e teste hipergeometrico (KEGG atualizado)\n")
cat("============================================================\n\n")

r1 <- test_overlap_pathways(pop_sig025$PATH, ora_up_sig$PATH, pop_gsea$PATH, ora_up$PATH, "POP(FDR<0.25) x SUI-UP(FDR<0.05)")
r2 <- test_overlap_pathways(pop_sig005$PATH, ora_up_sig$PATH, pop_gsea$PATH, ora_up$PATH, "POP(FDR<0.05) x SUI-UP(FDR<0.05)")
r3 <- test_overlap_pathways(pop_sig025$PATH, ora_down_sig$PATH, pop_gsea$PATH, ora_down$PATH, "POP(FDR<0.25) x SUI-DOWN(FDR<0.05)")
r4 <- test_overlap_pathways(pop_sig005$PATH, ora_down_sig$PATH, pop_gsea$PATH, ora_down$PATH, "POP(FDR<0.05) x SUI-DOWN(FDR<0.05)")

summary_df <- rbind(
  cbind(comparacao = "POP_FDR025_x_SUI_UP_FDR005", r1),
  cbind(comparacao = "POP_FDR005_x_SUI_UP_FDR005", r2),
  cbind(comparacao = "POP_FDR025_x_SUI_DOWN_FDR005", r3),
  cbind(comparacao = "POP_FDR005_x_SUI_DOWN_FDR005", r4)
)
write.csv(summary_df, "results/Teste_hipergeometrico_sobreposicao_vias_KEGGLIVE373.csv", row.names = FALSE)

cat("=== FIM DO SCRIPT ===\n")
