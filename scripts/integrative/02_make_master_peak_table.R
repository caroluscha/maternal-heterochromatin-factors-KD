# Master peak table
# Organized from: raw/scripts/processing_data/make_master_peak_table.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)
library(ggplot2)
library(patchwork)
library(car)
library(visreg)
library(viridis)
library(scales)
library(broom)
library(lme4)
library(lmerTest)
library(broom.mixed)
library(emmeans)

### Directories ###
tables_dir <- "../../reference/tables/"
counts_dir <- "../../rna-seq/processed/counts/featcounts/"
enrich_dir <- "../../chip-seq/processed/enrich/featcounts/"
metadata_dir <- "../../reference/metadata/"
anno_dir <- "../../reference/annotations/"
dir.create(out_summary_dir, showWarnings = F)

### Files ###
enrich_files <- list.files(enrich_dir, pattern = "_repeat_chip_avg.enrich4")
count_file <- "DBKW005HP1a1_mappedtodmel-all-chromosome-r6.61_repeat_featcounts_star_minus_strand.txt"
TE_express_file <- "nos_piwi_TE_TPM_gene_sum_norm_avg.txt"
piRNA_abu_file <- "pirna_rel_abu_table_avg.txt"
TE_list_file <- "dmel_TE_list_table.txt"
TE_copy_file <- "TE_copy_est_embryos_only.txt"

chip_metadata_file <- "piwi_metadata_chip_flybase.tsv"
express_metadata_file <- "piwi_metadata_RNA.tsv"

### Open files ###
TE_list_tab <- fread(file.path(anno_dir ,TE_list_file))

### Define variables ###
TE_list <- TE_list_tab$TE

peak_groups <- c(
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
  "control_master_emb_st4_H3K9me3",
  "control_master_emb_st5_H3K9me3",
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

### Construct ChIP peak table and merge with master table ###
TE_enrich_tab <- fread(file.path(enrich_dir, enrich_files[1]))[V1 %in% TE_list][,1]
peak_count_files <- list.files(tables_dir, "TE_subfam_peak_counts")
k <- 9
for (k in seq_along(peak_groups)) {
  peak_group <- peak_groups[k]
  print(peak_group)
  peak_count_file <- grep(peak_group, peak_count_files, value = T)
  peak_count <- fread(file.path(tables_dir, peak_count_file), select = c(1, 6))
  peak_count_final <- data.table(TE = peak_count$TE)
  peak_count_final[,(peak_group) := peak_count$num_peaks]
  master_table <- merge(master_table, peak_count_final, all.x = T)

}

data_master_table_file <- "RNAi_screen_peaks_TE_overlap_table.txt"
fwrite(master_table, file.path(tables_dir, data_master_table_file), sep = "\t", col.names = T)

