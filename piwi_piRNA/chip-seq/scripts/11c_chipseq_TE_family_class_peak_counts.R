# Peak counts per TE for each condition (narrow peaks assigned to one TE family each, 11b)
# Input:  ../processed/peaks/<condition>_narrow/<condition>_narrow_peaks_TE_fam_assigned.bed (11b)
#         ../../../reference/annotations/dmel_TE_list_table.txt (setup 04)
# Output: ../../../reference/tables/TE_subfam_peak_counts_<condition>.txt -> integrative 01 (TE master table)
# Organized from: raw/piwi_chip/scripts/processing_data/TEfam_class_peaks_overlap_counts.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)

### Directories ###
peaks_dir <- "../processed/peaks/"
metadata_dir <- "../../../reference/metadata/"
tables_dir <- "../../../reference/tables/"
anno_dir <- "../../../reference/annotations/"

### Files ###
TE_list_file <- "dmel_TE_list_table.txt"

### Open Files ###
TE_list_tab <- fread(file.path(anno_dir ,TE_list_file))
## Variables

metadata_tab <- fread(file.path(metadata_dir, "piwi_metadata_chip_flybase.tsv"))
genotypes <- sort(unique(metadata_tab$Condition))   # every condition in the sheet
genotypes <- c(genotypes, "control_master_emb_st4_H3K9me3", "control_master_emb_st5_H3K9me3")   # control master peaks (09b; integrative 01)


for (j in seq_along(genotypes)) {
  geno <- genotypes[j]
  peaks_geno_dir <- file.path(paste0(peaks_dir, geno,"_narrow"))

  TE_class_overlap_file <- list.files(path = peaks_geno_dir, pattern = "_narrow_peaks_TE_fam_assigned.bed")
  TE_class_overlap_tab <- fread(file.path(peaks_geno_dir, TE_class_overlap_file))
  TE_subfam_counts <- TE_class_overlap_tab[, .(num_peaks = .N), by = .(TE = V10)]
  TE_subfam_counts[, genotype := geno]
  setcolorder(TE_subfam_counts, c("genotype", "TE", "num_peaks"))
  TE_subfam_counts_final <- merge(TE_list_tab, TE_subfam_counts,  by = "TE")

  TE_subfam_counts_file <- paste0("TE_subfam_peak_counts_", geno, ".txt")

  fwrite(TE_subfam_counts_final, file.path(tables_dir, TE_subfam_counts_file), sep = "\t", col.names = T)

}

