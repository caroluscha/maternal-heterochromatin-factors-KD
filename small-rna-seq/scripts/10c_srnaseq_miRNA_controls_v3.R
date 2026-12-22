# miRNA normalization controls, version 3
# Organized from: raw/piwi_small_RNA/scripts/processing_data/get_mirna_ctrl3.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)

tables_dir <- "../../reference/tables/"

mirna_norm_files <- list.files(path = tables_dir, pattern = "_mirna_norm_list.txt")

mirna_norm_file1 <- mirna_norm_files[1]
mirna_norm_list1 <- fread(file.path(tables_dir, mirna_norm_file1))[[1]]

mirna_norm_file2 <- mirna_norm_files[2]
mirna_norm_list2 <- fread(file.path(tables_dir, mirna_norm_file2))[[1]]
