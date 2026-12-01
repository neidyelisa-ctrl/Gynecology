# Step 0: Build clean sample metadata for GSE208261 (POP dataset)
#
# Why this matters:
# - Control_D (ligament) must be excluded from the PRIMARY 18-sample design
#   because it introduces a tissue-composition confound (ligament vs vaginal
#   wall), not a disease effect.
# - POP_D / POP_Y are BOTH vaginal wall -> their D/Y split is a sequencing
#   batch effect, unrelated to tissue. We keep all 12 POP samples and handle
#   the batch effect by using preranked fgsea later (robust to batch),
#   not by excluding samples.

# ---- 0. Set the working directory ----
setwd("E:/POP+SUI FINAL PROJECT")

meta <- read.csv("data/GSE208261_sample_metadata.csv", stringsAsFactors = FALSE)

meta$tissue <- ifelse(meta$Tissue == "uterosacral ligaments", "ligament", "vaginal_wall")
meta$group  <- meta$Treatment  # "Control" or "POP"
meta$batch  <- substr(sub(".*_", "", meta$Title), 1, 1)  # "D" or "Y", works for both "Control_D1" and "POP_D1"

# Primary analysis set: exclude ligament Controls (Control_D) -> 18 samples
meta$include_primary18 <- !(meta$tissue == "ligament")

write.csv(meta, "data/GSE208261_metadata_clean.csv", row.names = FALSE)

cat("Total samples:", nrow(meta), "\n")
cat("Primary 18-sample set:", sum(meta$include_primary18), "\n")
print(table(meta$group, meta$tissue))
