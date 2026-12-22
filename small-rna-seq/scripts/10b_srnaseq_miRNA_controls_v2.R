# miRNA normalization controls, version 2
# Organized from: raw/piwi_small_RNA/scripts/processing_data/get_mirna_ctrl2.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(DESeq2)
library(ggplot2)
library(dplyr)
library(stringdist)
library(ggpubr)
library(data.table)
library(RefSeeker)

###directories
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
metadata_dir <- "../../reference/metadata/"
featcounts_dir <- "../processed/counts/featcounts/"

###file names
mirna_counts_files <- list.files(path = featcounts_dir, pattern = "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_mirna_featcounts.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
rep_counts_files <- list.files(path = featcounts_dir, pattern = "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_23_30bp_repeat_featcounts.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
mirna_norm_files <- list.files(path = tables_dir, pattern = "_mirna_norm_list.txt")

RNA_meta_file <- "piwi_metadata_small_RNA.tsv"
TE_list_file <- "dmel_transposon_sequence_set.fasta.fai"

###open files
meta_all <- read.table(file = file.path(metadata_dir, RNA_meta_file), sep = "\t", header = T)
row.names(meta_all) <- meta_all$Sample
TE_all <- fread(paste0(anno_dir, TE_list_file))
TE_list_tab <- fread(file.path(anno_dir,  TE_list_file))
TE_list <- sub("#.*", "", TE_list_tab$V1)

first_mirna_file <- mirna_counts_files[1]
mirna_all_counts_tab <- fread(file.path(featcounts_dir, first_mirna_file))[,1]

###define tables, lists, and variables
stages_all <- c("emb_unfer", "ova")

i <- 1
for (i in seq_along(meta_all$Library)) {
  lib <- meta_all$Library[i]
  sample_name <- meta_all$Sample[i]
  mirna_counts_file <- grep(lib, mirna_counts_files, value = T)
  mirna_counts <- fread(file.path(featcounts_dir, mirna_counts_file))[[7]]

  mirna_all_counts_tab <- mirna_all_counts_tab[,(sample_name) := mirna_counts]

}

meta_filtered <- meta_all #%>% filter(Tissue == "")
filter_colnames <- meta_filtered$Sample
mirna_counts_tab <- mirna_all_counts_tab[, ..filter_colnames]

mirna_counts_mat <- as.data.frame(cbind(Geneid = mirna_all_counts_tab$Geneid, mirna_counts_tab))
rownames(mirna_counts_mat) <- mirna_all_counts_tab$Geneid
mirna_dds <- DESeqDataSetFromMatrix(countData = mirna_counts_mat,
                                    colData = meta_filtered,
                                    design = ~RNAi,
                                    tidy = T)
mirna_dds <- estimateSizeFactors(mirna_dds)
mirna_des <- DESeq(mirna_dds)
mirna_res <- results(mirna_des)
mirna_res_datatable <- as.data.table(cbind(Geneid = row.names(mirna_counts_mat), mirna_res))
mirna_res_datatable_filtered1 <- mirna_res_datatable[pvalue > 0.1][log2FoldChange < 0.2][baseMean > 100]

norm_counts <- as.data.frame(counts(mirna_dds, normalized=TRUE))[mirna_res_datatable_filtered1$Geneid,][-1,]

ref_data <- as.data.frame(t(norm_counts))
ref_data_log <- log2(ref_data + 1)

res_reffinder <- rs_reffinder(ref_data_log)
reffinder_rank_table <- res_reffinder$rankTable

### looked at rank table and then use own judgement
crtl_miRNA <- c("dme-miR-11-3p", "dme-bantam-3p", "dme-miR-996-3p", "dme-miR-281-1-5p")

norm_counts_crtlmirna <- norm_counts[crtl_miRNA,]
norm_counts_crtlmirna <- cbind(Geneid = rownames(norm_counts_crtlmirna), norm_counts_crtlmirna)
fwrite(norm_counts_crtlmirna, file.path(tables_dir, "crtlmirna_deseq2_norm_counts.txt"), col.names = T, sep = "\t")

