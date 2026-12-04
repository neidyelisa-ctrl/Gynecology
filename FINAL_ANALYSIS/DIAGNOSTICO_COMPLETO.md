# Diagnóstico completo e plano de recomeço (2026-12-04)

Este documento lista **tudo** que já identificamos como certo, errado,
corrigido ou ainda em aberto neste projeto, para servir de base a um
recomeço limpo, validável do zero.

## 1. Dados de origem (não mudam)

- **POP**: GSE208261 (RNA-seq), desenho primário de 18 amostras
  (Control_Y + POP_D + POP_Y). `data/GSE208261_raw_counts.tsv`.
- **SUI**: Wei et al. 2020 (microarray), lista de genes significativos
  **já pré-filtrada pelos autores** (FC>=2, p<0,05) — não temos a lista
  completa não filtrada, nem o arquivo bruto do chip.

## 2. Decisões metodológicas estabelecidas (motivo documentado, não são erro)

| Decisão | Motivo |
|---|---|
| POP = GSEA preranked; SUI = ORA | Métodos diferentes forçados pela natureza dos dados: temos a lista ranqueada completa do POP, só a lista de significativos do SUI. |
| Ranking do GSEA = estatística `stat` do DESeq2 (Wald), não log2FC puro | Combina tamanho de efeito e precisão; prática padrão. |
| GSEA **preranked** (permutação de conjuntos de genes), não GSEA clássico (permutação de amostras) | O desenho POP tem lotes D/Y que desestabilizam a permutação de amostras. |
| ORA do SUI separado por direção (up/down) | Combinar as duas direções dilui/mascara vias que mudam predominantemente numa direção; também permite checar concordância de direção com o NES (sinalizado) do POP. |
| Excluir categoria KEGG "Human Diseases" do resultado | Vias de câncer/infecção compartilham genes de maquinaria genérica (stress, proliferação) com quase qualquer lista grande — aparecem "significativas" sem relação real com POP/SUI. |
| Fundo (universo) do ORA do SUI: KEGG padrão (todo o genoma anotado) como PRIMÁRIO; fundo do chip Agilent (GPL20115, identificação não 100% confirmada) como análise de sensibilidade SECUNDÁRIA | Não temos o chip real do artigo publicamente depositado; o genoma inteiro é o fallback defensável e não exige nenhuma suposição não verificável. |
| Não usar o universo do POP como fundo do SUI | Misturaria dois experimentos não relacionados (tecido, pacientes, tecnologia diferentes) sem justificativa estatística. |
| Não testar "todo chip possível até um bater" | Equivale a p-hacking — rejeitado explicitamente. |

## 3. Bugs reais encontrados e corrigidos

1. **`qvalueCutoff` padrão (0,2) do `enrichKEGG`/`enricher()`** pode
   descartar silenciosamente quase todas as linhas do resultado, mesmo
   com `pvalueCutoff=1`. Corrigido: sempre passar `qvalueCutoff = 1`
   explicitamente. Isso afetou a contagem de "vias testadas" reportada
   num resultado antigo do Script 6 (111 vs 352 reais) — **mas não
   mudou as vias significativas em si**, só escondia linhas não
   significativas da tabela.
2. **Conflação de duas métricas diferentes** ao comparar direção
   POP×SUI: "via SUI-significativa, olhar o sinal do NES no POP
   independente do POP ser significativo" (mais ampla) vs "via
   significativa nos DOIS lados" (mais estrita) — geravam números
   diferentes (63/49 vs 54/45) para o que parecia "a mesma pergunta".
   Corrigido: sempre rotular explicitamente qual das duas está sendo
   reportada.
3. **Lista de "vias sobrepostas" que não tinha sido filtrada por
   direção** — continha internamente alguns casos discordantes
   (sempre do lado "up"/ruído, nunca do lado "down" biologicamente
   relevante). Corrigido ao re-verificar do zero com `stopifnot()`.

## 4. O episódio do arquivo KEGG desatualizado (RESOLVIDO)

- Você rodou uma análise paralela, numa sessão diferente, que usava um
  arquivo de fundo (`KEGG_gene_pathway_mapping_usuaria.csv`) com só
  **5.868 genes / 229 vias** — muito menor que o KEGG real.
  Diagnosticado como vindo de uma anotação KEGG antiga/estática
  (provavelmente `KEGG.db`, pacote do Bioconductor congelado desde
  ~2011-2012), não do KEGG ao vivo.
- Você então baixou o KEGG **ao vivo** diretamente
  (`KEGG_gene_pathway_mapping_LIVE.csv`: 373 vias, 9.498 genes) e a
  outra sessão re-rodou tudo com esse fundo atualizado.
- **Conferido**: 373 vias / 9.498 genes é exatamente o que o KEGG
  retorna hoje numa consulta ao vivo — e é exatamente o que o nosso
  próprio pipeline (`clusterProfiler::gseKEGG`/`enrichKEGG`) **já usa
  automaticamente**, porque ele consulta o KEGG ao vivo por padrão,
  sem precisar de arquivo de fundo separado. Ou seja: **o nosso
  pipeline nunca teve o problema do arquivo desatualizado** — só a
  análise feita na outra sessão, que dependia de um arquivo estático.

## 5. O script caseiro de GSEA da sessão paralela (atenção)

A outra sessão não usou `clusterProfiler`/`fgsea` (método padrão,
revisado por pares, citável) — escreveu um GSEA **do zero**, com
permutação de rótulos de amostra + teste t de Welch + estatística de
enriquecimento própria. É uma abordagem com lógica estatística válida
(na verdade mais parecida com o `romer`, mais conservador), mas é
**código não testado/revisado**, diferente do método padrão da
literatura. **Decisão**: o resultado oficial da tese deve vir do
nosso pipeline estabelecido (`clusterProfiler`); o resultado da outra
sessão serve como confirmação independente adicional, não como
substituto.

## 6. Reconciliação dos números de sobreposição (a pergunta de hoje)

Reproduzi tudo com o nosso próprio pipeline, fundo padrão, POP e SUI a
FDR<0,05 nos dois lados:

| Via esse filtro aplicado? | SUI-up ∩ POP | SUI-down ∩ POP | Total |
|---|---|---|---|
| Sem excluir "Human Diseases" | 2 | 30 | **32** (bate com o número antigo) |
| Com o filtro "Human Diseases" (nosso critério desde o Script 6) | 1 | 20 | **21** |

O "28" da outra sessão é só a direção down, também sem excluir "Human
Diseases" (das 28, pelo menos 13 são câncer/infecção genéricos) — bem
próximo do nosso 30 (down, sem filtro). Nenhum número está "errado";
a diferença é só se o filtro de ruído foi aplicado e se as duas
direções foram somadas ou reportadas separadas.

**O número que deveria ser o OFICIAL para a tese: 21 vias** (1 up + 20
down), 100% concordantes em direção, incluindo TGF-beta signaling,
Focal adhesion, Adherens junction, Wnt signaling, ErbB signaling,
Axon guidance — fundo padrão KEGG, FDR<0,05 nos dois lados, categoria
"Human Diseases" excluída.

## 7. Estrutura do repositório (confuso, precisa de decisão)

O repositório tem, além de `FINAL_ANALYSIS/` (o pipeline limpo e
verificado, Scripts 1-9), outras pastas de sessões/tentativas
anteriores: `POP_SUI_DEG_GSEA_EN/`, `POP_vs_SUI_GSEA_Chen2006/`, `R/`
— dezenas de scripts exploratórios, alguns abandonados, alguns com
achados interessantes (ex: comparação com Chen2003/GSE53868), mas
**nenhum deles é o pipeline oficial da tese**. Isso é uma fonte de
confusão (inclusive foi o que gerou o episódio do arquivo KEGG
desatualizado).

## 8. Plano de recomeço proposto

1. `FINAL_ANALYSIS/` continua sendo a **única pasta oficial** da tese.
   As outras pastas ficam como "exploração/apoio", claramente
   rotuladas, nunca citadas como resultado principal.
2. Re-rodar os Scripts 1 → 9, em ordem, a partir dos dados brutos, no
   seu computador, confirmando cada saída comigo (do jeito que já
   estamos fazendo) — para ter 100% de certeza que não sobrou nenhum
   resíduo de execuções antigas.
3. Escrever o **Script 10**: teste final de sobreposição + concordância
   de direção, com o filtro "Human Diseases" já embutido, gerando o
   número oficial (21 vias) como saída única e documentada.
4. Atualizar o `STATUS_ATUAL.md` com os números definitivos e esta
   reconciliação, substituindo os números antigos (32/18) que agora
   sabemos que misturavam ruído.
5. Só então: painel de genes candidatos (Script 11), gráficos/figuras
   finais, e início da escrita.

**Pergunta para você**: concorda com esse plano — manter
`FINAL_ANALYSIS/` como única pasta oficial e tratar o resto como
apoio/exploração, sem apagar nada? Ou prefere que eu também organize/
limpe as outras pastas antes de seguir?
