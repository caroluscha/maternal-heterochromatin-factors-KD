# Differential expression between embryo stages
# Organized from: raw/piwi_RNA/scripts/processing_data/diff_express_emb_stages.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(DESeq2)
library(ggplot2)
library(dplyr)
library(stringdist)
library(ggpubr)
library(data.table)

###directories
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
metadata_dir <- "../../reference/metadata/"
featcounts_dir <- "../processed/counts/featcounts/"

###file names
gene_counts_files <- list.files(path = featcounts_dir, pattern = "gene_featcounts_star_minus_strand.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
rep_counts_files <- list.files(path = featcounts_dir, pattern = "repeat_featcounts_star_minus_strand.txt") %>%
  grep(pattern = "summary", invert = T, value = T)

RNA_meta_file <- "piwi_metadata_RNA.tsv"
TE_list_file <- "dmel_TE_list_table.txt"
#genes_list_files <- list.files(path = anno_dir, pattern = "_gene.saf")
#genes_bed_files <- list.files(path = anno_dir, pattern = "_gene.bed")

###open files
genotype <- "nos"
meta_all <- fread(file = file.path(metadata_dir, RNA_meta_file), sep = "\t", header = T) [RNAi == genotype]
TE_all <- fread(file.path(anno_dir, TE_list_file))

###define tables, lists, and variables
stages_all1 <- c("ova", "emb_st2_3","emb_st4E", "emb_st4LE", "emb_st5E")
stages_all2 <- c("emb_st2_3", "emb_st4E","emb_st4L", "emb_st5E", "emb_st5L")
#stages_all1 <- c("ova","emb_st2_3", "emb_st4E")
#stages_all2 <- c("emb_st2_3","emb_st4E", "emb_st4L")

first_nos_lib <- meta_all$Library_name[1]
first_nos_gene_file <- grep(first_nos_lib, gene_counts_files, value = T)
gene_list <- fread(file.path(featcounts_dir, first_nos_gene_file))[,1]
first_nos_rep_file <- grep(first_nos_lib, rep_counts_files, value = T)
repeat_list <- fread(file.path(featcounts_dir, first_nos_rep_file))[,1]

TE_list <- intersect(repeat_list$Geneid, TE_all$TE)

i <- 1
for (i in seq_along(stages_all1)){
#stage for this loop
  stge1 <- stages_all1[i]
  stge2 <- stages_all2[i]
  print(stge1)
  print(stge2)
#getting all files from species
  stge1_meta <- meta_all[Stage == stge1]
  stge2_meta <- meta_all[Stage == stge2]

  meta_stge <- rbind(stge1_meta, stge2_meta)

  counts_tab <- rbind(gene_list, repeat_list)

  j <- 1
  for (j in seq_along(meta_stge$Library_name)) {

    lib_name <- meta_stge$Library_name[j]
    count_name <- paste0(meta_stge$Sample[j])

    gene_counts_file <- grep(lib_name, gene_counts_files, value = T)
    gene_counts <- fread(file.path(featcounts_dir, gene_counts_file))[[7]]

    rep_counts_file <- grep(lib_name, rep_counts_files, value = T)
    rep_counts <- fread(file.path(featcounts_dir, rep_counts_file))[[7]]

    all_counts <- as.integer(round(c(gene_counts, rep_counts)))

    counts_tab <- counts_tab[,(count_name) := all_counts]

  }
  counts_mat <- as.data.frame(counts_tab)

  dds <- DESeqDataSetFromMatrix(countData = counts_mat,
                              colData = meta_stge,
                              design = ~Stage,
                              tidy = T)
  is_gene <- rownames(dds) %in% gene_list$Geneid
  dds <- estimateSizeFactors(dds, controlGenes = is_gene)

  des <- DESeq(dds)
  res <- results(des)
  res_dataframe <- data.frame("Geneid" = rownames(res),res)

  outfile <- paste0(genotype, "_", stge1, "_vs_",stge2, "_diff_express_all_star.txt")

  fwrite(res_dataframe, file = paste0(tables_dir,outfile), row.names = F, col.names = T, quote = F)

  TE_filtered <- counts_tab[Geneid %in% TE_list]

}

