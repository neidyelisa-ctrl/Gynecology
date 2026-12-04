# =============================================================================
# Baixa o mapeamento ATUAL (ao vivo) de genes -> vias KEGG, direto da API
# oficial do KEGG (rest.kegg.jp), para humano (hsa).
# Rode este script no seu computador (precisa de internet) - nao precisa de
# nenhum pacote do Bioconductor, so R base.
# Gera um CSV no mesmo formato do arquivo que voce ja tinha mandado antes
# (ENTREZID, SYMBOL opcional, PATH), para eu reusar nas analises.
# =============================================================================

setwd("E:/POP+SUI FG")  # ajuste pro caminho da sua pasta, se precisar
options(timeout = 600)  # 10 minutos - conexao via VPN pode ser instavel

baixar_com_tentativas <- function(url, destfile, tentativas = 3) {
  for (i in seq_len(tentativas)) {
    cat("  Tentativa", i, "de", tentativas, "...\n")
    ok <- tryCatch({
      download.file(url, destfile, method = "libcurl", quiet = TRUE)
      TRUE
    }, error = function(e) { cat("  Falhou:", conditionMessage(e), "\n"); FALSE })
    if (ok && file.exists(destfile) && file.size(destfile) > 0) return(invisible(TRUE))
    Sys.sleep(5)
  }
  stop("Nao consegui baixar ", url, " depois de ", tentativas, " tentativas.")
}

cat("Baixando lista de vias (nomes)...\n")
baixar_com_tentativas("https://rest.kegg.jp/list/pathway/hsa", "paths_tmp.txt")
paths_raw <- readLines("paths_tmp.txt")
paths_df <- do.call(rbind, strsplit(paths_raw, "\t"))
paths_df <- data.frame(PATH = sub("path:hsa", "", paths_df[,1]), Name = paths_df[,2])
cat("Total de vias humanas (hsa) no KEGG agora:", nrow(paths_df), "\n")
write.csv(paths_df, "KEGG_pathway_names_LIVE.csv", row.names = FALSE)

cat("Baixando mapeamento gene -> via (pode demorar alguns minutos, arquivo grande)...\n")
baixar_com_tentativas("https://rest.kegg.jp/link/pathway/hsa", "links_tmp.txt")
links_raw <- readLines("links_tmp.txt")
links_df <- do.call(rbind, strsplit(links_raw, "\t"))
links_df <- data.frame(
  ENTREZID = sub("hsa:", "", links_df[,1]),
  PATH = sub("path:hsa", "", links_df[,2])
)
cat("Total de associacoes gene-via:", nrow(links_df), "\n")
cat("Genes unicos:", length(unique(links_df$ENTREZID)), "\n")
cat("Vias unicas (com pelo menos 1 gene):", length(unique(links_df$PATH)), "\n")

write.csv(links_df, "KEGG_gene_pathway_mapping_LIVE.csv", row.names = FALSE)

cat("\nProntos: KEGG_pathway_names_LIVE.csv e KEGG_gene_pathway_mapping_LIVE.csv\n")
cat("Me manda os dois arquivos.\n")

file.remove("paths_tmp.txt", "links_tmp.txt")
