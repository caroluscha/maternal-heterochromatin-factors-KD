# TE master table: one row per TE with piRNA abundance, H3K9me3 enrichment, peak counts, TE copy estimate and annotated length
# Input:  ../../reference/annotations/dmel_TE_list_table.txt (setup 04)
#         ../../reference/tables/pirna_rel_abu_table_avg.txt (small RNA 11a; un-logged here)
#         ../chip-seq/processed/enrich/featcounts/<condition>_..._repeat_chip_avg.enrich4 (ChIP 08a)
#         ../../reference/tables/TE_subfam_peak_counts_<condition>.txt (ChIP 11c); TE_copy_est_embryos_only.txt (ChIP 15)
#         ../rna-seq/processed/featcounts/DBKW005HP1a1_..._repeat_featcounts_star_minus_strand.txt (RNA-seq 04; column 6 = annotated bp per TE, same in every library)
# Output: ../../reference/tables/piwi_project_TE_data_master_table.txt -> Fig 3A, 3C-E, S8-S13, S16
# Organized from: raw/scripts/processing_data/make_TE_master_table.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)

### Directories ###
tables_dir <- "../../reference/tables/"
counts_dir <- "../rna-seq/processed/featcounts/"
enrich_dir <- "../chip-seq/processed/enrich/featcounts/"
anno_dir <- "../../reference/annotations/"

### Files ###
enrich_files <- list.files(enrich_dir, pattern = "_repeat_chip_avg.enrich4")
count_file <- "DBKW005HP1a1_mappedtodmel-all-chromosome-r6.61_repeat_featcounts_star_minus_strand.txt"
piRNA_abu_file <- "pirna_rel_abu_table_avg.txt"
TE_list_file <- "dmel_TE_list_table.txt"
TE_copy_file <- "TE_copy_est_embryos_only.txt"

### Open files ###
TE_list_tab <- fread(file.path(anno_dir ,TE_list_file))

### Define variables ###
TE_list <- TE_list_tab$TE

chip_groups <- c("nos_emb_st4_H3K9me3", "nos_emb_st5_H3K9me3",
                 "piwi_no_driver_emb_st4_H3K9me3", "piwi_no_driver_emb_st5_H3K9me3",
                 "CanS_emb_st4_H3K9me3", "CanS_emb_st5_H3K9me3",
                 "piwi_emb_st4_H3K9me3", "piwi_emb_st5_H3K9me3")

pirna_groups <- c("piwi_ova", "nos_ova", "piwi_emb_unfer", "nos_emb_unfer" )

peak_groups <- c("control_master_emb_st4_H3K9me3",
                  "control_master_emb_st5_H3K9me3",
                  "piwi_emb_st4_H3K9me3",
                  "piwi_emb_st5_H3K9me3" )

### Construct master table starting from the TE list ###
master_table <- TE_list_tab

### Merge master table with piRNA data ###
pirna_tab <- fread(file.path(tables_dir, piRNA_abu_file))
nolog_pirna_tab <- cbind(pirna_tab[,1], 2^pirna_tab[,-1])
setnames(nolog_pirna_tab, old = pirna_groups,  new = paste0(pirna_groups, "_pirna"),  skip_absent = TRUE)
master_table <- merge(master_table, nolog_pirna_tab, by = "TE")

### Construct ChIP enrichment table and merge with master table ###
TE_enrich_tab <- fread(file.path(enrich_dir, enrich_files[1]))[V1 %in% TE_list][,1]
for (j in seq_along(chip_groups)) {
  chip_group <- chip_groups[j]
  print(chip_group)
  enrich_file <- grep(chip_group, enrich_files, value = T)
  group_enrich_tab <- fread(file.path(enrich_dir, enrich_file))[V1 %in% TE_list]
  TE_enrich_tab <- TE_enrich_tab[,(chip_group) := group_enrich_tab$V4]
}

setnames(TE_enrich_tab, old = "V1", new = "TE", skip_absent = TRUE)
master_table <- merge(master_table, TE_enrich_tab, by = "TE")

### Construct ChIP peak table and merge with master table ###
peak_count_files <- list.files(tables_dir, "TE_subfam_peak_counts")
for (k in seq_along(peak_groups)) {
  peak_group <- peak_groups[k]
  print(peak_group)
  peak_group_label <- paste0(peak_group, "_narrow_peaks")
  peak_count_file <- grep(peak_group, peak_count_files, value = T)
  peak_count <- fread(file.path(tables_dir, peak_count_file), select = c(1, 6))
  peak_count_final <- data.table(TE = peak_count$TE)
  peak_count_final[,(peak_group_label) := peak_count$num_peaks]
  master_table <- merge(master_table, peak_count_final, all.x = T)

}

### Construct TE copy number table and merge with master table ###
TE_copy_tab <- fread(file.path(tables_dir, TE_copy_file), select = c(1,2,3))

master_table <- merge(master_table, TE_copy_tab)

### Construct TE bp total annotated table and merge with master table ###
count_tab <-  fread(file.path(counts_dir, count_file))[,c(1,6)]
setnames(count_tab, c("Geneid", "Length"), c("TE", "Anno_Length"))

master_table <- merge(master_table, count_tab)

data_master_table_file <- "piwi_project_TE_data_master_table.txt"
fwrite(master_table, file.path(tables_dir, data_master_table_file), sep = "\t", col.names = T)

