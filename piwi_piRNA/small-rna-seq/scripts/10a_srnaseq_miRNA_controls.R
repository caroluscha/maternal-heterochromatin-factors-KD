# miRNA normalization controls (geNorm, ctrlGene), separately for ovaries and unfertilized eggs
# Keeps miRNAs with >= 30 reads in every library of the tissue, then those with geNorm average M < 1
# Input:  ../processed/featcounts/<lib>_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_mirna_featcounts.txt (09a)
# Output: ../../../reference/tables/ova_mirna_norm_list.txt, emb_unfer_mirna_norm_list.txt (-> 10b)
# Organized from: raw/piwi_small_RNA/scripts/processing_data/get_mirna_ctrl.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)
library(ctrlGene)
library(dplyr)

### Directories ###
counts_dir <- "../processed/featcounts/"
sRNA_metadata_dir <- "../../../reference/metadata/"
out_dir <- "../../../reference/tables/"

### Files ###
mirna_files <- list.files(path = counts_dir ,pattern = "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_mirna_featcounts.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
sRNA_metadata_file <- "piwi_metadata_small_RNA.tsv"

### Open files ###
meta_all <- fread(file = file.path(sRNA_metadata_dir, sRNA_metadata_file), sep = "\t", header = T)

### Define global variables ###
tissue_all <- c("ova", "emb_unfer")

for (i in seq_along(tissue_all)) {
  tissue <- tissue_all[i]
  meta_tissue <- meta_all[Tissue == tissue]
  first_lib <- meta_tissue$Library[1]
  first_mirna_file <- grep(first_lib, mirna_files, value = T)
  mirna_counts_tab <- fread(file.path(counts_dir, first_mirna_file))[,1]
  for (j in seq_along(meta_tissue$Library)) {
    mirna_library <- meta_tissue$Library[j]
    mirna_file <- grep(mirna_library, mirna_files, value = T)
    mirna_counts <- fread(file.path(counts_dir, mirna_file))[[7]]
    sample_name <- meta_tissue$Sample[j]
    mirna_counts_tab <- mirna_counts_tab[,(sample_name) := mirna_counts]
  }
  sample_cols <- names(mirna_counts_tab[,-1])
  mirna_counts_nozero <- mirna_counts_tab[rowSums(mirna_counts_tab[, ..sample_cols] == 0) == 0]
  mirna_counts_final <- mirna_counts_nozero[apply(mirna_counts_nozero[, ..sample_cols], 1, min) >= 30]

  ctrlgene_mat <- apply(mirna_counts_final[,-1], 1, function(x) x / min(x))
  colnames(ctrlgene_mat) <- mirna_counts_final$Geneid

  mirna_M <- geNorm(ctrlgene_mat)
  mirna_M_ordered <- mirna_M[order(mirna_M$Avg.M), ]

  mirna_M_final <- as.data.table(mirna_M_ordered)[Avg.M < 1]

  mirna_M_file <- paste0(tissue,"_mirna_norm_list.txt")
  fwrite(mirna_M_final, file.path(out_dir, mirna_M_file), sep = "\t", col.names = T)
}
