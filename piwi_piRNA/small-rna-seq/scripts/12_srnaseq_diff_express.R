# Differential piRNA abundance, piwi KD vs nos-Gal4, in ovaries and unfertilized eggs (DESeq2, design ~RNAi)
# miRNA and repeat (23-30 nt) counts in one table; size factors from the control miRNAs only (controlGenes)
# Run for unstranded, plus and minus strand repeat counts
# Input:  ../processed/featcounts/<lib>_..._23_30bp_{,plus_strand_,minus_strand_}repeat_featcounts.txt, _mirna_featcounts.txt (09a)
#         ../../../reference/tables/final_mirna_norm_list.txt (10b; read without a header, all 22 control miRNAs)
# Output: ../../../reference/tables/nos_piwi_<tissue>_diff_express{,_plus,_minus}_piRNA.txt
#           -> Fig 3C-E, S8, S13, S16 (unstranded)
# Organized from: raw/piwi_small_RNA/scripts/processing_data/diff_express_sRNA.R
# STATUS: reviewed (Dec 30, 2026)
library(DESeq2)
library(dplyr)
library(data.table)

###directories
tables_dir <- "../../../reference/tables/"
anno_dir <- "../../../reference/annotations/"
metadata_dir <- "../../../reference/metadata/"
featcounts_dir <- "../processed/featcounts/"

###File names
mirna_counts_files <- list.files(path = featcounts_dir, pattern = "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_mirna_featcounts.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
RNA_meta_file <- "piwi_metadata_small_RNA.tsv"
TE_list_file <- "dmel_transposon_sequence_set.fasta.fai"
mirna_norm_file <- "final_mirna_norm_list.txt"

# strand: repeat count file pattern (09a) -> output tag
strand_sets <- data.table(
  pattern = c("_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_23_30bp_repeat_featcounts.txt",
              "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_23_30bp_plus_strand_repeat_featcounts.txt",
              "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_23_30bp_minus_strand_repeat_featcounts.txt"),
  tag = c("", "_plus", "_minus")
)

###open files
meta_all <- fread(file = file.path(metadata_dir, RNA_meta_file), sep = "\t", header = T)
TE_list_tab <- fread(file.path(anno_dir,  TE_list_file))
TE_list <- sub("#.*", "", TE_list_tab$V1)
mirna_norm_list <- fread(file.path(tables_dir, mirna_norm_file), header = FALSE)[[1]]

###define tables, lists, and variables
stages_all <- c("emb_unfer", "ova")

for (k in seq_len(nrow(strand_sets))) {
rep_counts_files <- list.files(path = featcounts_dir, pattern = strand_sets$pattern[k]) %>%
  grep(pattern = "summary", invert = T, value = T)

for (i in seq_along(stages_all)){
#stage for this loop
  stge <- stages_all[i]
  print(stge)
  nos_stge_meta <- meta_all[Tissue == stge][RNAi == "nos"]
  piwi_stge_meta <- meta_all[Tissue == stge][RNAi == "piwi"]

  meta_stge <- rbind(nos_stge_meta, piwi_stge_meta)

  first_nos_lib <- nos_stge_meta$Library[1]
  first_nos_mirna_file <- grep(first_nos_lib, mirna_counts_files, value = T)
  mirna_list <- fread(file.path(featcounts_dir, first_nos_mirna_file))[,1]
  first_nos_rep_file <- grep(first_nos_lib, rep_counts_files, value = T)
  repeat_list <- fread(file.path(featcounts_dir, first_nos_rep_file))[,1]

  counts_tab <- rbind(mirna_list, repeat_list)

  for (j in seq_along(meta_stge$Library)) {

    lib_name <- meta_stge$Library[j]
    count_name <- paste0(meta_stge$RNAi[j], "_", meta_stge$Replicate[j])

    mirna_counts_file <- grep(lib_name, mirna_counts_files, value = T)
    mirna_counts <- fread(file.path(featcounts_dir, mirna_counts_file))[,7]
    names(mirna_counts) <- "counts"

    rep_counts_file <- grep(lib_name, rep_counts_files, value = T)
    rep_counts <- fread(file.path(featcounts_dir, rep_counts_file))[,7]

    names(rep_counts) <- "counts"

    all_counts <- as.integer(round(rbind(mirna_counts, rep_counts)[[1]]))

    counts_tab <- counts_tab[,(count_name) := all_counts]

  }

  TE_filter_list <- c(mirna_list$Geneid, TE_list)
  TE_counts_tab <- counts_tab[Geneid %in% TE_filter_list]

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

  outfile <- paste0("nos_piwi_", stge, "_diff_express", strand_sets$tag[k], "_piRNA.txt")

  fwrite(res_dataframe, file = paste0(tables_dir,outfile), row.names = F, col.names = T, quote = F)

}
}
