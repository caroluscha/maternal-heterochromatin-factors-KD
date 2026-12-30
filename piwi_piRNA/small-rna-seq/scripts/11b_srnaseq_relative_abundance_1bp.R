# piRNA abundance at each TE consensus position (1bp), normalized to the control miRNAs, per library and averaged per group
# log2(mean 1bp coverage / geometric mean of the control miRNA reads x 1e3 + 1); unstranded, plus and minus strand
# Input:  ../processed/genome_coverage/1bp/<lib>_..._transposon_sequence_set_23_30bp_filtered{,_plus,_minus}_1bp_sorted_meancov.bed (09c)
#         ../processed/featcounts/<lib>_..._mirna_featcounts.txt (09a); ../../../reference/tables/final_mirna_norm_list.txt (10b)
# Output: ../../../reference/tables/pirna_CPM_TEcon_table{,_plus,_minus}_1bp_{reps,avg}.txt -> Fig 3F-G (plus, minus avg)
# Organized from: raw/piwi_small_RNA/scripts/processing_data/get_sRNA_rel_abu_1bp.R
# STATUS: reviewed (Dec 30, 2026)
library(dplyr)
library(data.table)
library(psych)

###directories
counts_dir <- "../processed/featcounts/"
counts_1bp_dir <- "../processed/genome_coverage/1bp/"
sRNA_metadata_dir <- "../../../reference/metadata/"
table_dir <- "../../../reference/tables/"

###file names
mirna_files <- list.files(path = counts_dir ,pattern = "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_mirna_featcounts.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
sRNA_metadata_file <- "piwi_metadata_small_RNA.tsv"
mirna_norm_file <- "final_mirna_norm_list.txt"

# strand: 1bp coverage file pattern (09c) -> output name
strand_sets <- data.table(
  pattern = c("_ncRNAfiltered_mappedtodmel_transposon_sequence_set_23_30bp_filtered_1bp_sorted_meancov.bed",
              "_ncRNAfiltered_mappedtodmel_transposon_sequence_set_23_30bp_filtered_plus_1bp_sorted_meancov.bed",
              "_ncRNAfiltered_mappedtodmel_transposon_sequence_set_23_30bp_filtered_minus_1bp_sorted_meancov.bed"),
  out_name = c("pirna_CPM_TEcon_table_1bp", "pirna_CPM_TEcon_table_plus_1bp", "pirna_CPM_TEcon_table_minus_1bp")
)

###open files and setup variables
meta_all <- fread(file = file.path(sRNA_metadata_dir, sRNA_metadata_file), sep = "\t", header = T)
mirna_norm_list <- fread(file.path(table_dir, mirna_norm_file))[[1]]

srna_conditions <- c("nos_ova", "piwi_ova",
                     "nos_emb_unfer", "piwi_emb_unfer"
)

for (k in seq_len(nrow(strand_sets))) {
  srna_files <- list.files(path = counts_1bp_dir, pattern = strand_sets$pattern[k]) %>%
    grep(pattern = "summary", invert = T, value = T)
  TE_order <- fread(file.path(counts_1bp_dir, srna_files[1]), select = c(1,3))[,V1 := sub("#.*", "", V1)]

  TE_sRNA_CPM_avg <- data.table(TE = TE_order$V1,
                                Position = TE_order$V3)
  TE_sRNA_CPM_reps <- data.table(TE = TE_order$V1,
                                 Position = TE_order$V3)

  for (i in seq_along(srna_conditions)) {
    group_name <- srna_conditions[i]
    meta_group <- meta_all[Group == group_name]

    reps_to_avg <- data.table()
    for (j in seq_along(meta_group$Group)) {

      lib_name <- meta_group$Library[j]
      repli_name <- meta_group$Sample[j]
      srna_file <- grep(lib_name, srna_files, value = T)
      srna_counts <- fread(file.path(counts_1bp_dir, srna_file), select = c(1,3,7))[,V1 := sub("#.*", "", V1)]

      mirna_file <- grep(lib_name, mirna_files, value = T)
      mirna_counts <- fread(file.path(counts_dir, mirna_file))[Geneid %in% mirna_norm_list]

      mirna_norm_factor <- geometric.mean(mirna_counts[[7]])
      srna_norm <- srna_counts[[3]]/mirna_norm_factor * 1e3 + 1

      TE_sRNA_CPM_reps <- TE_sRNA_CPM_reps[,(repli_name) := log2(srna_norm)]
      reps_to_avg <- reps_to_avg[,(repli_name) := log2(srna_norm)]

    }
    avg_srna_norm <- rowMeans(reps_to_avg)
    TE_sRNA_CPM_avg <- TE_sRNA_CPM_avg[, (group_name) := avg_srna_norm]

  }

  fwrite(TE_sRNA_CPM_reps, file.path(table_dir, paste0(strand_sets$out_name[k], "_reps.txt")), col.names = T, sep = "\t")
  fwrite(TE_sRNA_CPM_avg, file.path(table_dir, paste0(strand_sets$out_name[k], "_avg.txt")), col.names = T, sep = "\t")
}
