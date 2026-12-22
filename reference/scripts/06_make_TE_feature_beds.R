# TE feature BEDs
# Organized from: raw/scripts/processing_data/make_TE_featbeds.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)

### Directories ###
anno_dir <- "../../reference/annotations/"
feat_dir <- "../../reference/annotations/feature_beds/"

### Files ###
TE_list_file <- "dmel_TE_list_table.txt"
TE_bed_file <- "dmel-all-chromosome-r6.61.fasta_rm_TE_only.sorted.bed"

### Open Files ###
TE_list_tab <-  fread(file.path(anno_dir, TE_list_file))
TE_bed <- fread(file.path(feat_dir, TE_bed_file))

TE_fam_all <- unique(TE_list_tab$Family)
i <- 1
for (i in seq_along(TE_fam_all)){
  TE_fam <- TE_fam_all[i]
  TE_bed_fam <- TE_bed[V8 == TE_fam]

  out_bed <- paste0("dmel-all-chromosome-r6.61_", TE_fam, "_only.bed")
  fwrite(TE_bed_fam, file.path(feat_dir, out_bed), sep = "\t", col.names = F)

}
