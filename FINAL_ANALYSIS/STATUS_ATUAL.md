# Status atual da análise POP vs SUI (atualizado em 2026-12-03)

## Onde paramos

A tese compara POP (GSE208261, RNA-seq, 18 amostras primárias) com SUI
(Wei et al. 2020, microarray, lista de DEGs pré-filtrada pelos autores).

## Decisões metodológicas já tomadas (não precisam ser revisitadas)

1. **POP**: DESeq2, desenho primário de 18 amostras (Control_Y + POP_D + POP_Y),
   critério de significância = p bruto < 0,05 e |log2FC| >= 1.
2. **SUI**: dados vêm pré-filtrados pelos autores (FC>=2, p<0,05) — não temos
   como afrouxar ou obter a lista completa não filtrada.
3. **Plataforma do SUI identificada** (melhor inferência, não confirmada
   pelos autores): GPL20115 (Agilent-067406, Arraystar Human CBC lncRNA+mRNA
   V4.0) — bate com fabricante, contagem de lncRNA (40914 vs 40173 do artigo)
   e contagem de genes mRNA (19708 vs 20730 do artigo).
4. **ORA do SUI deve ser feita SEPARADA por direção** (genes up e down em
   listas diferentes) — combinar tudo numa lista só dilui/mascara vias que
   mudam predominantemente numa direção. Usar os dois fundos (KEGG padrão E
   o fundo do chip) como análise de sensibilidade.
5. **Vias significativas em POP mas não em SUI (ou vice-versa) pela
   contagem bruta**: não é um problema — o achado real está na
   **concordância de direção** das vias que aparecem nos dois.

## Resultado principal (verificado do zero em 2026-12-03)

POP (18 amostras, GSEA) vs SUI (separado por direção, ORA):
- Fundo padrão KEGG: 32 vias significativas nos dois lados, **100% concordantes**
  em direção (p=2.3e-10). Contagem também significativa (p=0.012).
- Fundo do chip: 18 vias significativas nos dois lados, **100% concordantes**
  (p=3.8e-6). Contagem também significativa (p=0.0025).

Vias centrais que aparecem nos dois, sempre na mesma direção (reprimidas):
Focal adhesion, TGF-beta signaling pathway, Regulation of actin cytoskeleton,
Adherens junction, Wnt signaling pathway, Chemokine signaling pathway,
Estrogen signaling pathway, Axon guidance, Cytoskeleton in muscle cells,
ErbB signaling pathway.

## Painel final de genes candidatos (mais rigoroso, 2026-12-03)

Lógica: genes leading-edge do GSEA do POP (745) -> interseção com DEG oficial
do POP (47, p=3.55e-08 vs acaso) -> interseção com DEG oficial do SUI, mesma
direção (7 genes finais):

| Gene | Direção | TPM vaginal (GTEx) |
|---|---|---|
| SORBS1 | down | 36.0 |
| GREM1  | down | 33.2 |
| LDB3   | down | 8.8 |
| KCNK3  | down | 4.0 |
| ANGPT4 | down | 3.5 |
| TUBB3  | up   | 1.2 |
| IGSF1  | down | 0.7 (abaixo do limiar de expressão -- elo mais fraco) |

Checado no STRING: **esses 7 genes NÃO interagem diretamente entre si**
(0 interações, p=1.0) — são módulos funcionais independentes que convergem
no mesmo tema biológico (citoesqueleto/adesão/ECM), não um complexo físico.

## O que NÃO é significativo (reportar honestamente, não esconder)

- Sobreposição de GENES brutos (POP todo vs SUI todo, combinado ou
  separado por direção): nunca significativa, em nenhuma variação testada.
- Sobreposição de VIAS por contagem bruta, usando a lista combinada
  (não separada por direção) do SUI: não significativa.

## Pendências / próximos passos

1. Escrever scripts formais atualizados (SUI separado por direção desde o
   início; comparação final com POP) para a usuária rodar no computador dela.
2. Gerar gráficos/figuras do painel final de 7 genes e das vias concordantes.
3. Considerar extrair um artigo científico dos achados (exigência da
   faculdade dela) -- discutir com o orientador antes de submeter.
4. Script 7 (6 vs 6, replicando desenho do artigo de referência PMID
   36176289): POP_D vs Control_Y é a melhor aproximação encontrada
   (não confirmada diretamente no texto do artigo).

## Como retomar

Toda a análise reproduzível está em `scripts/` (numerados em ordem),
`results/` e `data/` neste repositório, branch
`claude/deg-gsea-pathway-analysis-tl3nzg`. Este arquivo é o ponto de
partida para entender o estado atual sem precisar reler tudo.
