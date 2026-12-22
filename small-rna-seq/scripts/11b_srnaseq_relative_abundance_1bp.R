# piRNA relative abundance from 1bp coverage
# Organized from: raw/piwi_small_RNA/scripts/processing_data/get_sRNA_rel_abu_1bp.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)
library(psych)

###directories
counts_dir <- "../processed/counts/featcounts/"
counts_1bp_dir <- "../processed/counts/1bp/"
sRNA_metadata_dir <- "../../reference/metadata/"
anno_dir <- "../../reference/annotations/"
table_dir <- "../../reference/tables/"
output_dir <- "../processed/counts/CPM/"

###file names
mirna_files <- list.files(path = counts_dir ,pattern = "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_mirna_featcounts.txt") %>%
  grep(pattern = "summary", invert = T, value = T)

srna_files <- list.files(path = counts_1bp_dir, pattern = "_ncRNAfiltered_mappedtodmel_transposon_sequence_set_23_30bp_filtered_1bp_sorted_meancov.bed") %>%
  grep(pattern = "summary", invert = T, value = T)
TE_list_file <- "dmel_TE_list_table.txt"
sRNA_metadata_file <- "piwi_metadata_small_RNA.tsv"
mirna_norm_file <- "final_mirna_norm_list.txt"
# out_reps_file <- "pirna_rel_abu_table_minus_reps.txt"
# out_avg_file <- "pirna_rel_abu_table_minus_avg.txt"
# out_reps_file <- "pirna_rel_abu_table_copy_norm_reps.txt"
# out_avg_file <- "pirna_rel_abu_table_copy_norm_avg.txt"
TE_copy_file <- "TE_copy_est_embryos_only.txt"
out_reps_file <- "pirna_CPM_TEcon_table_1bp_reps.txt"
out_avg_file <- "pirna_CPM_TEcon_table_1bp_avg.txt"

###open files and setup variables
TE_list_tab <- fread(file.path(anno_dir, TE_list_file))
#TE_list <- fread(file.path(counts_dir, srna_files[1]))[Geneid %in% TE_list_tab$TE][[1]]
TE_list <- TE_list_tab$TE
TE_list_tab <- TE_list_tab[TE %in% TE_list][, TE := factor(TE, levels = TE_list)]
setorder(TE_list_tab, TE)
meta_all <- fread(file = file.path(sRNA_metadata_dir, sRNA_metadata_file), sep = "\t", header = T)#[Tissue != "ova"] #filter ova when doing TEcopy number normalization
mirna_norm_list <- fread(file.path(table_dir, mirna_norm_file))[[1]]
TE_copy_tab <- fread(file.path(table_dir, TE_copy_file))

TE_order <- fread(file.path(counts_1bp_dir, srna_files[1]), select = c(1,3))[,V1 := sub("#.*", "", V1)]

srna_conditions <- c("nos_ova", "piwi_ova",
                     "nos_emb_unfer", "piwi_emb_unfer"
)

TE_sRNA_CPM_avg <- data.table(TE = TE_order$V1,
                              Position = TE_order$V3)
TE_sRNA_CPM_reps <- data.table(TE = TE_order$V1,
                               Position = TE_order$V3)
i <- 1

for (i in seq_along(srna_conditions)) {
  group_name <- srna_conditions[i]
  meta_group <- meta_all[Group == group_name]

  reps_to_avg <- data.table()
  j <- 1
  for (j in seq_along(meta_group$Group)) {

    lib_name <- meta_group$Library[j]
    repli_name <- meta_group$Sample[j]
    geno <- meta_group$RNAi[j]
    copy_colname <- paste0(geno, "_TE_cov")
    TE_copy <- TE_copy_tab[[(copy_colname)]]
    srna_file <- grep(lib_name, srna_files, value = T)
    srna_counts <- fread(file.path(counts_1bp_dir, srna_file), select = c(1,3,7))[,V1 := sub("#.*", "", V1)]

    mirna_file <- grep(lib_name, mirna_files, value = T)
    mirna_counts <- fread(file.path(counts_dir, mirna_file))[Geneid %in% mirna_norm_list]

    mirna_norm_factor <- geometric.mean(mirna_counts[[7]])
    srna_norm <- srna_counts[[3]]/mirna_norm_factor * 1e3 + 1
    #srna_norm <- srna_counts[[7]]/mirna_norm_factor/TE_copy * 1e6 + 1

    TE_sRNA_CPM_reps <- TE_sRNA_CPM_reps[,(repli_name) := log2(srna_norm)]
    reps_to_avg <- reps_to_avg[,(repli_name) := log2(srna_norm)]

  }
  avg_srna_norm <- rowMeans(reps_to_avg)
  TE_sRNA_CPM_avg <- TE_sRNA_CPM_avg[, (group_name) := avg_srna_norm]

}

fwrite(TE_sRNA_CPM_reps, file.path(table_dir, out_reps_file), col.names = T, sep = "\t")
fwrite(TE_sRNA_CPM_avg, file.path(table_dir, out_avg_file), col.names = T, sep = "\t")

