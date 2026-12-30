# Final miRNA normalization list: miRNAs stable in both ovaries and unfertilized eggs
# Overlap of the two geNorm lists from 10a, in the ovary list order, one miRNA per line (no header)
# Input:  ../../../reference/tables/ova_mirna_norm_list.txt, emb_unfer_mirna_norm_list.txt (10a)
# Output: ../../../reference/tables/final_mirna_norm_list.txt -> 11a, 11b (normalization factor = geometric mean of these miRNAs)
# Organized from: raw/piwi_small_RNA/scripts/processing_data/get_mirna_ctrl3.R (unfinished in raw; this reproduces the final list used)
# STATUS: reviewed (Dec 30, 2026)
library(data.table)

tables_dir <- "../../../reference/tables/"

ova_mirna_list <- fread(file.path(tables_dir, "ova_mirna_norm_list.txt"))[[1]]
egg_mirna_list <- fread(file.path(tables_dir, "emb_unfer_mirna_norm_list.txt"))[[1]]

final_mirna_list <- intersect(ova_mirna_list, egg_mirna_list)

fwrite(data.table(final_mirna_list), file.path(tables_dir, "final_mirna_norm_list.txt"), col.names = F)
