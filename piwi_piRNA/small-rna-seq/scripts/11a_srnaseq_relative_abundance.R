# piRNA relative abundance per TE: 23-30 nt reads normalized to the control miRNAs, per library and averaged per group
# log2(piRNA reads / geometric mean of the control miRNA reads x 1e3 + 1)
# Run for six count sets: genome repeats and TE consensus, each unstranded, plus and minus strand
# Input:  ../processed/featcounts/<lib>_..._23_30bp_{,plus_strand_,minus_strand_}repeat_featcounts.txt (09a, genome)
#         ../processed/featcounts/<lib>_..._23_30bp_{,plus_strand_,minus_strand_}TEcon_featcounts.txt (09b, TE consensus)
#         ../processed/featcounts/<lib>_..._mirna_featcounts.txt (09a); ../../../reference/tables/final_mirna_norm_list.txt (10b)
# Output: ../../../reference/tables/pirna_rel_abu_table{,_plus,_minus}_{reps,avg}.txt (genome)
#           -> Fig 3A, S9-S16 via integrative 01 (unstranded avg), minus avg
#         ../../../reference/tables/pirna_CPM_TEcon_table{,_plus,_minus}_{reps,avg}.txt (TE consensus) -> Fig S7 (unstranded avg)
# Organized from: raw/piwi_small_RNA/scripts/processing_data/get_sRNA_rel_abu.R
# STATUS: reviewed (Dec 30, 2026)
library(dplyr)
library(data.table)
library(psych)

###directories
counts_dir <- "../processed/featcounts/"
sRNA_metadata_dir <- "../../../reference/metadata/"
anno_dir <- "../../../reference/annotations/"
table_dir <- "../../../reference/tables/"

###file names
mirna_files <- list.files(path = counts_dir ,pattern = "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_mirna_featcounts.txt") %>%
  grep(pattern = "summary", invert = T, value = T)
TE_list_file <- "dmel_TE_list_table.txt"
sRNA_metadata_file <- "piwi_metadata_small_RNA.tsv"
mirna_norm_file <- "final_mirna_norm_list.txt"

# count set: input file pattern -> output name
count_sets <- data.table(
  pattern = c("_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_23_30bp_repeat_featcounts.txt",
              "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_23_30bp_plus_strand_repeat_featcounts.txt",
              "_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61_23_30bp_minus_strand_repeat_featcounts.txt",
              "_ncRNAfiltered_mappedtodmel_transposon_sequence_set_23_30bp_TEcon_featcounts.txt",
              "_ncRNAfiltered_mappedtodmel_transposon_sequence_set_23_30bp_plus_strand_TEcon_featcounts.txt",
              "_ncRNAfiltered_mappedtodmel_transposon_sequence_set_23_30bp_minus_strand_TEcon_featcounts.txt"),
  out_name = c("pirna_rel_abu_table", "pirna_rel_abu_table_plus", "pirna_rel_abu_table_minus",
               "pirna_CPM_TEcon_table", "pirna_CPM_TEcon_table_plus", "pirna_CPM_TEcon_table_minus")
)

###open files and setup variables
TE_list_tab <- fread(file.path(anno_dir, TE_list_file))
meta_all <- fread(file = file.path(sRNA_metadata_dir, sRNA_metadata_file), sep = "\t", header = T)
mirna_norm_list <- fread(file.path(table_dir, mirna_norm_file))[[1]]

srna_conditions <- c("nos_ova", "piwi_ova",
                     "nos_emb_unfer", "piwi_emb_unfer"
)

for (k in seq_len(nrow(count_sets))) {
  srna_files <- list.files(path = counts_dir, pattern = count_sets$pattern[k]) %>%
    grep(pattern = "summary", invert = T, value = T)
  TE_list <- fread(file.path(counts_dir, srna_files[1]))[Geneid %in% TE_list_tab$TE][[1]]
  TE_order <- TE_list

  TE_sRNA_CPM_avg <- data.table(TE = TE_order)
  TE_sRNA_CPM_reps <- data.table(TE = TE_order)

  for (i in seq_along(srna_conditions)) {
    group_name <- srna_conditions[i]
    meta_group <- meta_all[Group == group_name]

    reps_to_avg <- data.table()
    for (j in seq_along(meta_group$Group)) {

      lib_name <- meta_group$Library[j]
      repli_name <- meta_group$Sample[j]
      srna_file <- grep(lib_name, srna_files, value = T)
      srna_counts <- fread(file.path(counts_dir, srna_file))[Geneid %in% TE_list]

      mirna_file <- grep(lib_name, mirna_files, value = T)
      mirna_counts <- fread(file.path(counts_dir, mirna_file))[Geneid %in% mirna_norm_list]

      mirna_norm_factor <- geometric.mean(mirna_counts[[7]])
      srna_norm <- srna_counts[[7]]/mirna_norm_factor * 1e3 + 1

      TE_sRNA_CPM_reps <- TE_sRNA_CPM_reps[,(repli_name) := log2(srna_norm)]
      reps_to_avg <- reps_to_avg[,(repli_name) := log2(srna_norm)]

    }
    avg_srna_norm <- rowMeans(reps_to_avg)
    TE_sRNA_CPM_avg <- TE_sRNA_CPM_avg[, (group_name) := avg_srna_norm]

  }

  fwrite(TE_sRNA_CPM_reps, file.path(table_dir, paste0(count_sets$out_name[k], "_reps.txt")), col.names = T, sep = "\t")
  fwrite(TE_sRNA_CPM_avg, file.path(table_dir, paste0(count_sets$out_name[k], "_avg.txt")), col.names = T, sep = "\t")
}
