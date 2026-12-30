# Differential expression (DESeq2), piwi KD vs nos-Gal4 at each stage (ova, st2/3, st4E, st4L); design ~RNAi
# Genes and repeats counted together; fractional repeat counts (featureCounts --fraction) rounded to integers
# Input:  ../processed/featcounts/<lib>_..._gene_featcounts_star_minus_strand.txt, _repeat_featcounts_star_minus_strand.txt (04)
# Output: ../../../reference/tables/nos_piwi_<stage>_diff_express_all_star.txt -> Fig 4B, 4D, 4E
# Organized from: raw/piwi_RNA/scripts/processing_data/diff_express.R
# STATUS: reviewed (Dec 30, 2026)
library(DESeq2)
library(dplyr)
library(data.table)

###directories
tables_dir <- "../../../reference/tables/"
metadata_dir <- "../../../reference/metadata/"
featcounts_dir <- "../processed/featcounts/"

###file names
gene_counts_files <- list.files(path = featcounts_dir, pattern = "gene_featcounts_star_minus_strand.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
rep_counts_files <- list.files(path = featcounts_dir, pattern = "repeat_featcounts_star_minus_strand.txt") %>%
  grep(pattern = "summary", invert = T, value = T)

RNA_meta_file <- "piwi_metadata_RNA.tsv"

###open files
meta_all <- fread(file = file.path(metadata_dir, RNA_meta_file), sep = "\t", header = T)
###define tables, lists, and variables
stages_all <- c("emb_st2_3","emb_st4E", "emb_st4L", "ova")
for (i in seq_along(stages_all)){
#stage for this loop
  stge <- stages_all[i]
  print(stge)
  nos_stge_meta <- meta_all[Stage == stge][RNAi == "nos"]
  piwi_stge_meta <- meta_all[Stage == stge][RNAi == "piwi"]

  meta_stge <- rbind(nos_stge_meta, piwi_stge_meta)

  first_nos_lib <- nos_stge_meta$Library_name[1]
  first_nos_gene_file <- grep(first_nos_lib, gene_counts_files, value = T)
  gene_list <- fread(file.path(featcounts_dir, first_nos_gene_file))[,1]
  first_nos_rep_file <- grep(first_nos_lib, rep_counts_files, value = T)
  repeat_list <- fread(file.path(featcounts_dir, first_nos_rep_file))[,1]

  counts_tab <- rbind(gene_list, repeat_list)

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

}

