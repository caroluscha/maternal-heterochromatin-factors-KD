# TPM from 1bp coverage
# Organized from: raw/piwi_RNA/scripts/processing_data/get_TPM_1bp.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)

### Directories ###
metadata_dir <- "../../reference/metadata/"
counts_dir <- "../processed/counts/featcounts/"
anno_dir <- "../../reference/annotations/"
bed_dir <- "../processed/counts/1bp"
gene_list_dir <- "../../reference/annotations/"
tables_dir <- "../../reference/tables/"

### Files ###
metadata_file <- "piwi_metadata_RNA.tsv"
gene_counts_files <- list.files(counts_dir, pattern = "_mappedtodmel-all-chromosome-r6.61_gene_featcounts_star_minus_strand.txt") %>%
  grep(pattern = "summary", value = T, invert = T)
repeat_counts_files <- list.files(counts_dir, pattern = "_mappedtodmel-all-chromosome-r6.61_repeat_featcounts_star.txt") %>%
  grep(pattern = "summary", value = T, invert = T)
TE_copy_file <- "TE_copy_est_embryos_only.txt"
TE_list_file <- "dmel_TE_list_table.txt"
gene_list_file <- "dmel-all-r6.61_coding_genes_only.bed"

### Open Files ###
meta_tab_all <- fread(file.path(metadata_dir, metadata_file))#[ RNAi != "HP1a"][ Stage != "ova"]
TE_list_tab <- fread(file.path(anno_dir, TE_list_file))
gene_list_tab <- fread(file.path(anno_dir, "feature_beds/", gene_list_file))
TE_copy_tab <- fread(file.path(tables_dir, TE_copy_file))

### Define Variables ###
TE_TPM_tab <- fread(file.path(counts_dir, repeat_counts_files[1]))[,1][Geneid %in% TE_list_tab$TE]
TE_TPM_copy_norm_tab <- fread(file.path(counts_dir, repeat_counts_files[1]))[,1][Geneid %in% TE_list_tab$TE]
gene_list <- sub(pattern = ".*Name=", replacement = "", x = gene_list_tab$V10) %>%
  sub(pattern = ";.*", replacement = "")
TE_list <- TE_TPM_tab[[1]]
TE_list_tab <- TE_list_tab[TE %in% TE_list][, TE := factor(TE, levels = TE_list)]
setorder(TE_list_tab, TE)
gene_TPM_tab <- fread(file.path(counts_dir, gene_counts_files[1]))[,1][Geneid %in% gene_list]
group_names <- unique(meta_tab_all$Group)
TE_copy_tab <- fread(file.path(tables_dir, TE_copy_file))

TE_avg_TPM_tab <- fread(file.path(counts_dir, repeat_counts_files[1]))[,1][Geneid %in% TE_list]
TE_avg_TPM_copy_norm_tab <- fread(file.path(counts_dir, repeat_counts_files[1]))[,1][Geneid %in% TE_list]
gene_avg_TPM_tab <- fread(file.path(counts_dir, gene_counts_files[1]))[,1][Geneid %in% gene_list]
i <- 1
for (i in seq_along(meta_tab_all$Library_name)) {
  lib <- meta_tab_all$Library_name[i]
  sample_name <- meta_tab_all$Sample[i]
  geno <- meta_tab_all$RNAi[i]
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

  ### Calculate TE TPM (normalized by gene RPK sum and copy number) ###
  copy_colname <- paste0(geno, "_TE_cov")
  TE_copy <- TE_copy_tab[[(copy_colname)]]
  # TE_TPM_copy_norm <- (TE_counts_tab[[7]] / TE_con_length / TE_copy) * 1000 / gene_RPK_sum * 1e6 *1000 + 1

  ### Add TPM values to table ###
  gene_TPM_tab <- gene_TPM_tab[, (sample_name) := log2(gene_TPM)]
  TE_TPM_tab <- TE_TPM_tab[, (sample_name) := log2(TE_TPM)]
  # TE_TPM_copy_norm_tab <- TE_TPM_copy_norm_tab[, (sample_name) := log2(TE_TPM_copy_norm)]

  }

gene_TPM_file <- "nos_piwi_gene_TPM_repli.txt"
TE_TPM_file <- "nos_piwi_TE_TPM_TEgeno_gene_sum_norm_repli.txt"
TE_TPM_copy_norm_file <- "nos_piwi_TE_TPM_gene_sum_TE_copy_norm_repli.txt"
#fwrite(gene_TPM_tab, file.path(tables_dir, gene_TPM_file), sep = "\t", col.names = T)
fwrite(TE_TPM_tab, file.path(tables_dir, TE_TPM_file), sep = "\t", col.names = T)
#fwrite(TE_TPM_copy_norm_tab, file.path(tables_dir, TE_TPM_copy_norm_file), sep = "\t", col.names = T)

j <- 1
for (j in seq_along(group_names)) {
  group_name <- group_names[j]
  meta_group <- meta_tab_all[Group == group_name]$Sample

  gene_TPM_group_tab <- gene_TPM_tab[, ..meta_group]
  gene_avg_TPM <- rowMeans(gene_TPM_group_tab)
  gene_avg_TPM_tab <- gene_avg_TPM_tab[, (group_name) := gene_avg_TPM]

  TE_TPM_group_tab <- TE_TPM_tab[, ..meta_group]
  TE_avg_TPM <- rowMeans(TE_TPM_group_tab)
  TE_avg_TPM_tab <- TE_avg_TPM_tab[, (group_name) := TE_avg_TPM]

  # TE_TPM_copy_norm_group_tab <- TE_TPM_copy_norm_tab[, ..meta_group]
  # TE_copy_norm_avg_TPM <- rowMeans(TE_TPM_copy_norm_group_tab)
  # TE_copy_norm_avg_TPM_tab <- TE_avg_TPM_copy_norm_tab[, (group_name) := TE_copy_norm_avg_TPM]
  }

gene_avg_TPM_file <- "nos_piwi_gene_TPM_avg.txt"
TE_avg_TPM_file <- "nos_piwi_TE_TPM_TEgeno_gene_sum_norm_avg.txt"
TE_copy_norm_TPM_file <- "nos_piwi_TE_TPM_gene_sum_TE_copy_norm_avg.txt"
#fwrite(gene_avg_TPM_tab, file.path(tables_dir, gene_avg_TPM_file), sep = "\t", col.names = T)
fwrite(TE_avg_TPM_tab, file.path(tables_dir, TE_avg_TPM_file), sep = "\t", col.names = T)
#fwrite(TE_copy_norm_avg_TPM_tab, file.path(tables_dir, TE_copy_norm_TPM_file), sep = "\t", col.names = T)

