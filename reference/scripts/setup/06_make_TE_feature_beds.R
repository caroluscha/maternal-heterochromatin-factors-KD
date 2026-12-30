# TE feature BEDs: one BED of RepeatMasker TE insertions per TE family
# Organized from: raw/scripts/processing_data/make_TE_featbeds.R
# STATUS: reviewed (Dec 30, 2026)
# Run from reference/scripts/setup/
# Input:  ../../annotations/dmel_TE_list_table.txt (setup 04)
#         ../../annotations/feature_beds/dmel-all-chromosome-r6.61.fasta_rm_TE_only.sorted.bed (setup 01b; column 8 = family)
# Output: ../../annotations/feature_beds/dmel-all-chromosome-r6.61_<family>_only.bed -> setup 08 (per-family density)
library(data.table)

### Directories ###
anno_dir <- "../../annotations/"
feat_dir <- "../../annotations/feature_beds/"

### Files ###
TE_list_file <- "dmel_TE_list_table.txt"
TE_bed_file <- "dmel-all-chromosome-r6.61.fasta_rm_TE_only.sorted.bed"

### Open Files ###
TE_list_tab <-  fread(file.path(anno_dir, TE_list_file))
TE_bed <- fread(file.path(feat_dir, TE_bed_file))

TE_fam_all <- unique(TE_list_tab$Family)
for (i in seq_along(TE_fam_all)){
  TE_fam <- TE_fam_all[i]
  TE_bed_fam <- TE_bed[V8 == TE_fam]

  out_bed <- paste0("dmel-all-chromosome-r6.61_", TE_fam, "_only.bed")
  fwrite(TE_bed_fam, file.path(feat_dir, out_bed), sep = "\t", col.names = F)

}
