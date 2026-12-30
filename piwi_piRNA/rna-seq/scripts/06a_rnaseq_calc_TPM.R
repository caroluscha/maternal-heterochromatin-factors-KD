# TPM for genes and TEs (RepeatMasker TE families), per library and averaged per group
# Gene TPM: reads / length x 1000 (RPK), scaled to the total gene RPK x 1e6, + 0.001
# TE TPM: reads / TE length x 1000, divided by the total gene RPK x 1e6 (gene scale), + 0.1; all values log2
# Input:  ../processed/featcounts/<lib>_..._gene_featcounts_star_minus_strand.txt, _repeat_featcounts_star_minus_strand.txt (04)
# Output: ../../../reference/tables/nos_piwi_TE_TPM_TEgeno_gene_sum_norm_avg.txt -> Fig 4A, 4C, S17 (+ _repli per library)
#         ../../../reference/tables/nos_piwi_gene_TPM_avg.txt (+ _repli)
# Organized from: raw/piwi_RNA/scripts/processing_data/get_TPM.R
# STATUS: reviewed (Dec 30, 2026)
library(dplyr)
library(data.table)

### Directories ###
metadata_dir <- "../../../reference/metadata/"
counts_dir <- "../processed/featcounts/"
anno_dir <- "../../../reference/annotations/"
tables_dir <- "../../../reference/tables/"

### Files ###
metadata_file <- "piwi_metadata_RNA.tsv"
gene_counts_files <- list.files(counts_dir, pattern = "_mappedtodmel-all-chromosome-r6.61_gene_featcounts_star_minus_strand.txt") %>%
  grep(pattern = "summary", value = T, invert = T)
repeat_counts_files <- list.files(counts_dir, pattern = "_mappedtodmel-all-chromosome-r6.61_repeat_featcounts_star_minus_strand.txt") %>%
  grep(pattern = "summary", value = T, invert = T)
TE_list_file <- "dmel_TE_list_table.txt"
gene_list_file <- "dmel-all-r6.61_coding_genes_only.bed"

### Open Files ###
meta_tab_all <- fread(file.path(metadata_dir, metadata_file))#[ RNAi != "HP1a"][ Stage != "ova"]
TE_list_tab <- fread(file.path(anno_dir, TE_list_file))
gene_list_tab <- fread(file.path(anno_dir, "feature_beds/", gene_list_file))

### Define Variables ###
TE_TPM_tab <- fread(file.path(counts_dir, repeat_counts_files[1]))[,1][Geneid %in% TE_list_tab$TE]
gene_list <- sub(pattern = ".*Name=", replacement = "", x = gene_list_tab$V10) %>%
  sub(pattern = ";.*", replacement = "")
TE_list <- TE_TPM_tab[[1]]
TE_list_tab <- TE_list_tab[TE %in% TE_list][, TE := factor(TE, levels = TE_list)]
setorder(TE_list_tab, TE)
gene_TPM_tab <- fread(file.path(counts_dir, gene_counts_files[1]))[,1][Geneid %in% gene_list]
group_names <- unique(meta_tab_all$Group)

TE_avg_TPM_tab <- fread(file.path(counts_dir, repeat_counts_files[1]))[,1][Geneid %in% TE_list]
gene_avg_TPM_tab <- fread(file.path(counts_dir, gene_counts_files[1]))[,1][Geneid %in% gene_list]
for (i in seq_along(meta_tab_all$Library_name)) {
  lib <- meta_tab_all$Library_name[i]
  sample_name <- meta_tab_all$Sample[i]
  TE_counts_file <- grep(lib, repeat_counts_files, value = T)
  TE_counts_tab <- fread(file.path(counts_dir, TE_counts_file))[
    Geneid %in% TE_list]
  gene_counts_file <- grep(lib, gene_counts_files, value = T)
  gene_counts_tab <- fread(file.path(counts_dir, gene_counts_file))[Geneid %in% gene_list]

  ### Calculate Gene TPM ###
  gene_RPK <- (gene_counts_tab[[7]] / gene_counts_tab[[6]]) * 1000
  gene_RPK_sum <- sum(gene_RPK)
  gene_TPM <- gene_RPK /gene_RPK_sum * 1e6 + 0.001

  ### Calculate TE TPM (normalized by gene RPK sum) ###

  TE_con_length <- TE_list_tab$Length
  TE_TPM <- (TE_counts_tab[[7]]) / TE_con_length * 1000 / gene_RPK_sum * 1e6 + 0.1

  ### Add TPM values to table ###
  gene_TPM_tab <- gene_TPM_tab[, (sample_name) := log2(gene_TPM)]
  TE_TPM_tab <- TE_TPM_tab[, (sample_name) := log2(TE_TPM)]

  }

gene_TPM_file <- "nos_piwi_gene_TPM_repli.txt"
TE_TPM_file <- "nos_piwi_TE_TPM_TEgeno_gene_sum_norm_repli.txt"
fwrite(gene_TPM_tab, file.path(tables_dir, gene_TPM_file), sep = "\t", col.names = T)
fwrite(TE_TPM_tab, file.path(tables_dir, TE_TPM_file), sep = "\t", col.names = T)

for (j in seq_along(group_names)) {
  group_name <- group_names[j]
  meta_group <- meta_tab_all[Group == group_name]$Sample

  gene_TPM_group_tab <- gene_TPM_tab[, ..meta_group]
  gene_avg_TPM <- rowMeans(gene_TPM_group_tab)
  gene_avg_TPM_tab <- gene_avg_TPM_tab[, (group_name) := gene_avg_TPM]

  TE_TPM_group_tab <- TE_TPM_tab[, ..meta_group]
  TE_avg_TPM <- rowMeans(TE_TPM_group_tab)
  TE_avg_TPM_tab <- TE_avg_TPM_tab[, (group_name) := TE_avg_TPM]

  }

gene_avg_TPM_file <- "nos_piwi_gene_TPM_avg.txt"
TE_avg_TPM_file <- "nos_piwi_TE_TPM_TEgeno_gene_sum_norm_avg.txt"
fwrite(gene_avg_TPM_tab, file.path(tables_dir, gene_avg_TPM_file), sep = "\t", col.names = T)
fwrite(TE_avg_TPM_tab, file.path(tables_dir, TE_avg_TPM_file), sep = "\t", col.names = T)

