# Differential expression (DESeq2)
# Organized from: raw/piwi_RNA/scripts/processing_data/diff_express.R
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
TE_list_file <- "dmel_transposon_sequence_set.fasta.fai"
#genes_list_files <- list.files(path = anno_dir, pattern = "_gene.saf")
#genes_bed_files <- list.files(path = anno_dir, pattern = "_gene.bed")

###open files
meta_all <- fread(file = file.path(metadata_dir, RNA_meta_file), sep = "\t", header = T)
TE_all <- fread(paste0(anno_dir, TE_list_file))
TE_list_tab <- fread(file.path(anno_dir,  TE_list_file))
TE_list <- sub("#.*", "", TE_list_tab$V1)
###define tables, lists, and variables
stages_all <- c("emb_st2_3","emb_st4E", "emb_st4L", "ova")
#species_full <- c("D. albomicans", "D. kepuluana", "D. nasuta", "D. pallidifrons", "D.s. sulfurigaster")
i <- 4
for (i in seq_along(stages_all)){
#stage for this loop
  stge <- stages_all[i]
  print(stge)
#getting all files from species
  nos_stge_meta <- meta_all[Stage == stge][RNAi == "nos"]
  piwi_stge_meta <- meta_all[Stage == stge][RNAi == "piwi"]

  meta_stge <- rbind(nos_stge_meta, piwi_stge_meta)

  first_nos_lib <- nos_stge_meta$Library_name[1]
  first_nos_gene_file <- grep(first_nos_lib, gene_counts_files, value = T)
  gene_list <- fread(file.path(featcounts_dir, first_nos_gene_file))[,1]
  first_nos_rep_file <- grep(first_nos_lib, rep_counts_files, value = T)
  repeat_list <- fread(file.path(featcounts_dir, first_nos_rep_file))[,1]

  counts_tab <- rbind(gene_list, repeat_list)

  j <- 1
  for (j in seq_along(meta_stge$Library_name)) {

    lib_name <- meta_stge$Library_name[j]
    count_name <- paste0(meta_stge$RNAi[j], "_", meta_stge$Replicate[j])

    gene_counts_file <- grep(lib_name, gene_counts_files, value = T)
    gene_counts <- fread(file.path(featcounts_dir, gene_counts_file))[,7]

    rep_counts_file <- grep(lib_name, rep_counts_files, value = T)
    rep_counts <- fread(file.path(featcounts_dir, rep_counts_file))[,7]

    all_counts <- as.integer(round(rbind(gene_counts, rep_counts)[[1]]))

    counts_tab <- counts_tab[,(count_name) := all_counts]

  }
  counts_mat <- as.data.frame(counts_tab)
  rownames(counts_mat) <- counts_tab$Geneid

  dds <- DESeqDataSetFromMatrix(countData = counts_mat,
                              colData = meta_stge,
                              design = ~RNAi,
                              tidy = T)

  des <- DESeq(dds)
  res <- results(des)
  res_dataframe <- data.frame("Geneid" = rownames(res),res)

  outfile <- paste0("nos_piwi_", stge, "_diff_express_all_star.txt")

  fwrite(res_dataframe, file = paste0(tables_dir,outfile), row.names = F, col.names = T, quote = F)

  TE_filtered <- counts_tab[Geneid %in% TE_list]

}

