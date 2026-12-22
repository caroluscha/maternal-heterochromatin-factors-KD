# Differential piRNA abundance
# Organized from: raw/piwi_small_RNA/scripts/processing_data/diff_express_sRNA.R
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

###File names
mirna_counts_files <- list.files(path = featcounts_dir, pattern = "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_mirna_featcounts.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
rep_counts_files <- list.files(path = featcounts_dir, pattern = "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_23_30bp_plus_strand_repeat_featcounts.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
mirna_norm_files <- list.files(path = tables_dir, pattern = "_mirna_norm_list.txt")
TE_counts_out_file <- "TE_piRNA_counts.txt"

RNA_meta_file <- "piwi_metadata_small_RNA.tsv"
TE_list_file <- "dmel_transposon_sequence_set.fasta.fai"

###open files
meta_all <- fread(file = file.path(metadata_dir, RNA_meta_file), sep = "\t", header = T)
TE_all <- fread(paste0(anno_dir, TE_list_file))
TE_list_tab <- fread(file.path(anno_dir,  TE_list_file))
TE_list <- sub("#.*", "", TE_list_tab$V1)
first_nos_lib <- meta_all$Library[1]
first_nos_rep_file <- grep(first_nos_lib, rep_counts_files, value = T)
TE_counts_only_tab <- fread(file.path(featcounts_dir, first_nos_rep_file))[Geneid %in%  TE_list][,1]

###define tables, lists, and variables
stages_all <- c("emb_unfer", "ova")
#species_full <- c("D. albomicans", "D. kepuluana", "D. nasuta", "D. pallidifrons", "D.s. sulfurigaster")
i <- 1
for (i in seq_along(stages_all)){
#stage for this loop
  stge <- stages_all[i]
  print(stge)
#getting all files from species
  nos_stge_meta <- meta_all[Tissue == stge][RNAi == "nos"]
  piwi_stge_meta <- meta_all[Tissue == stge][RNAi == "piwi"]

  meta_stge <- rbind(nos_stge_meta, piwi_stge_meta)

  first_nos_lib <- nos_stge_meta$Library[1]
  first_nos_mirna_file <- grep(first_nos_lib, mirna_counts_files, value = T)
  mirna_list <- fread(file.path(featcounts_dir, first_nos_mirna_file))[,1]
  first_nos_rep_file <- grep(first_nos_lib, rep_counts_files, value = T)
  repeat_list <- fread(file.path(featcounts_dir, first_nos_rep_file))[,1]

  counts_tab <- rbind(mirna_list, repeat_list)
  mirna_norm_file <- grep(stge, mirna_norm_files, value = T)
  #mirna_norm_list <- fread(file.path(tables_dir, mirna_norm_file))[[1]]
  #mirna_norm_list <- c("dme-miR-11-3p", "dme-bantam-3p", "dme-miR-996-3p", "dme-miR-281-1-5p")
  mirna_norm_list <- c("dme-miR-311-5p",   "dme-miR-279-3p",   "dme-miR-1010-3p",  "dme-miR-2b-2-5p",  "dme-miR-92b-3p",   "dme-miR-1006-3p",
   "dme-miR-14-3p",    "dme-miR-996-5p",   "dme-miR-965-3p",   "dme-miR-999-3p",   "dme-miR-1003-3p",  "dme-miR-988-3p",
   "dme-miR-1012-3p",  "dme-miR-281-1-5p", "dme-miR-281-2-5p", "dme-miR-375-3p",   "dme-miR-13b-2-5p", "dme-miR-190-5p",
  "dme-miR-92a-5p",   "dme-miR-275-3p",   "dme-miR-33-5p",    "dme-miR-305-3p")

  j <- 1
  for (j in seq_along(meta_stge$Library)) {

    lib_name <- meta_stge$Library[j]
    count_name <- paste0(meta_stge$RNAi[j], "_", meta_stge$Replicate[j])
    TE_count_name <- meta_stge$Sample[j]

    mirna_counts_file <- grep(lib_name, mirna_counts_files, value = T)
    mirna_counts <- fread(file.path(featcounts_dir, mirna_counts_file))[,7]
    names(mirna_counts) <- "counts"

    rep_counts_file <- grep(lib_name, rep_counts_files, value = T)
    rep_counts <- fread(file.path(featcounts_dir, rep_counts_file))[,7]

    names(rep_counts) <- "counts"

    all_counts <- as.integer(round(rbind(mirna_counts, rep_counts)[[1]]))

    counts_tab <- counts_tab[,(count_name) := all_counts]
    TE_counts_only_tab[, (TE_count_name) := floor(TE_counts)]

  }

  TE_filter_list <- c(mirna_list$Geneid, TE_list)
  TE_counts_tab <- counts_tab[Geneid %in% TE_filter_list]
  mirna_counts_tab <- counts_tab[Geneid %in% mirna_list$Geneid]

  ### Using DESeq2 to find miRNA that are not diff expressed between treatment and control ###
  mirna_counts_mat <- as.data.frame(mirna_counts_tab)
  rownames(mirna_counts_mat) <- mirna_counts_tab$Geneid
  mirna_dds <- DESeqDataSetFromMatrix(countData = mirna_counts_mat,
                                colData = meta_stge,
                                design = ~RNAi,
                                tidy = T)
  mirna_dds <- estimateSizeFactors(mirna_dds)
  mirna_des <- DESeq(mirna_dds)
  mirna_res <- results(mirna_des)
  mirna_res_datatable <- as.data.table(data.frame("Geneid" = rownames(mirna_res),mirna_res))
  mirna_res_datatable_filtered <- mirna_res_datatable[pvalue > 0.1][log2FoldChange < 0.2][baseMean > 100]

  counts_mat <- as.data.frame(TE_counts_tab)
  rownames(counts_mat) <- TE_counts_tab$Geneid
  dds <- DESeqDataSetFromMatrix(countData = counts_mat,
                              colData = meta_stge,
                              design = ~RNAi,
                              tidy = T)
  is_control <- rownames(dds) %in% mirna_norm_list
  dds <- estimateSizeFactors(dds, controlGenes = is_control)
  des <- DESeq(dds)
  res <- results(des)
  res_dataframe <- data.frame("Geneid" = rownames(res),res)

  outfile <- paste0("nos_piwi_", stge, "_diff_express_plus_piRNA.txt")

  fwrite(res_dataframe, file = paste0(tables_dir,outfile), row.names = F, col.names = T, quote = F)

  #TE_filtered <- counts_tab[Geneid %in% TE_list]

}

fwrite(TE_counts_only_tab, file = file.path(tables_dir,TE_counts_out_file), row.names = F, col.names = T, quote = F, sep = "\t")
