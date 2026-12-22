# Master TE enrichment table
# Organized from: raw/scripts/processing_data/make_master_TE_enrich_table.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)

### Directories ###
tables_dir <- "../../reference/tables/"
enrich_dir <- "../../chip-seq/processed/enrich/featcounts/"
metadata_dir <- "../../reference/metadata/"
anno_dir <- "../../reference/annotations/"
dir.create(out_summary_dir, showWarnings = F)

### Files ###
enrich_files <- list.files(enrich_dir, pattern = "_repeat_chip_avg.enrich4")
count_file <- "DBKW005HP1a1_mappedtodmel-all-chromosome-r6.61_repeat_featcounts_star_minus_strand.txt"
TE_list_file <- "dmel_TE_list_table.txt"

chip_metadata_file <- "piwi_metadata_chip_flybase.tsv"
express_metadata_file <- "piwi_metadata_RNA.tsv"

### Open files ###
TE_list_tab <- fread(file.path(anno_dir ,TE_list_file))

### Define variables ###
TE_list <- TE_list_tab$TE

enrich_groups <- c(
  "Adar_emb_st5_H3K9me3",
  "Add_emb_st5_H3K9me3",
  "Ago2_emb_st5_H3K9me3",
  "Blank_emb_st5_H3K9me3",
  "CG1229_emb_st5_H3K9me3",
  "CG12769_emb_st5_H3K9me3",
  "CG14438_emb_st5_H3K9me3",
  "CG2127_emb_st5_H3K9me3",
  "CanS_emb_st4_H3K9me3",
  "CanS_emb_st5_H3K9me3",
  "Chn_emb_st5_H3K9me3",
  "Crol_emb_st5_H3K9me3",
  "DI_emb_st5_H3K9me3",
  "Fk506_emb_st5_H3K9me3",
  "G9a_emb_st5_H3K9me3",
  "GL00363_emb_st5_H3K9me3",
  "HP1a_emb_st4_H3K9me3",
  "HP1a_emb_st5_H3K9me3",
  "Hnf4_emb_st5_H3K9me3",
  "MTA-like_emb_st5_H3K9me3",
  "Orc2_emb_st5_H3K9me3",
  "Su_var_3_9_emb_st5_H3K9me3",
  "TopII_emb_st5_H3K9me3",
  "Trl_emb_st5_H3K9me3",
  "bon_emb_st5_H3K9me3",
  "egg_emb_st5_H3K9me3",
  "fl_2_emb_st5_H3K9me3",
  "jmu_emb_st5_H3K9me3",
  "nos_emb_st4_H3K9me3",
  "nos_emb_st5_H3K9me3",
  "piwi_emb_st4_H3K9me3",
  "piwi_emb_st5_H3K9me3",
  "piwi_no_driver_emb_st4_H3K9me3",
  "piwi_no_driver_emb_st5_H3K9me3"
)
master_table <- data.table(TE = TE_list)

k <- 2
for (k in seq_along(enrich_groups)) {
  enrich_group <- enrich_groups[k]
  print(enrich_group)
  enrich_file <- grep(enrich_group, enrich_files, value = T)
  enrich_tab <- fread(file.path(enrich_dir, enrich_file), select = c(1,4))[V1 %in% TE_list]
  setnames(enrich_tab, c("V1", "V4"), c("TE", enrich_group))
  master_table <- merge(master_table, enrich_tab, by = "TE")

}

data_master_table_file <- "RNAi_screen_TE_h3k9me3_enrich_table.txt"
fwrite(master_table, file.path(tables_dir, data_master_table_file), sep = "\t", col.names = T)

