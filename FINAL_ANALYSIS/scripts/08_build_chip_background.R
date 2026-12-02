# Step 8: Build the SUI microarray chip background (universe) for ORA.
#
# The Wei et al. 2020 paper used an Agilent-067406 "Human CBC lncRNA +
# mRNA microarray V4.0" chip (most likely platform match found: GEO
# accession GPL20115 -- confirmed by manufacturer, lncRNA probe count
# (40914 vs. the paper's reported 40173), and mRNA gene count (19708
# vs. the paper's reported 20730). This is NOT a 100%-confirmed
# identification (the paper doesn't give the GEO platform ID directly),
# but it is the best-supported match we found after an extensive search
# (GEO, ArrayExpress, GitHub, file metadata, author contact info).
#
# This background matters because the default KEGG background (every
# human gene KEGG has ever annotated to a pathway, ~9500 genes) is not
# what this specific chip could physically measure -- using the real
# chip's gene list is the more statistically correct choice IF the
# platform identification is right.

suppressPackageStartupMessages({
  library(dplyr)
})

setwd("E:/POP+SUI FINAL PROJECT")

# ---- Download the platform's full probe annotation table from GEO ----
# This is a large file (~40 MB), may take a minute to download.
platform_url <- "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL20115&targ=self&view=data&form=text"
platform_file <- "data/GPL20115_platform_full.txt"

if (!file.exists(platform_file)) {
  download.file(platform_url, destfile = platform_file, mode = "wb")
}

lines <- readLines(platform_file)
header_end <- which(lines == "!platform_table_begin")
platform <- read.delim(platform_file, skip = header_end, header = TRUE,
                        sep = "\t", quote = "", comment.char = "", fill = TRUE)

cat("Total probes on the chip:", nrow(platform), "\n")

# ---- Keep only mRNA probes (exclude lncRNA probes and control probes) ----
mrna <- platform %>%
  filter(!is.na(mRNA_ProbeName), mRNA_ProbeName != "", ControlType == 0)

cat("mRNA probes:", nrow(mrna), "\n")

# ---- Extract the unique set of Entrez Gene IDs -- this IS the background ----
chip_universe <- mrna %>%
  filter(EntrezGeneID != "", !is.na(EntrezGeneID), EntrezGeneID != "None") %>%
  pull(EntrezGeneID) %>%
  unique()

cat("Chip background (unique genes):", length(chip_universe), "\n")
cat("(Paper reports ~20730 coding genes -- this is the closest match found)\n")

writeLines(as.character(chip_universe), "data/SUI_chip_background_entrez.txt")
cat("\nSaved: data/SUI_chip_background_entrez.txt (one Entrez ID per line)\n")
cat("This file is read by Script 9 as the 'universe' for the SUI ORA.\n")
