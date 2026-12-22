# Peak counts per TE family and class
# Organized from: raw/piwi_chip/scripts/processing_data/TEfam_class_peaks_overlap_counts.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)
library(ggplot2)
library(ggrepel)

### Directories ###
peaks_dir <- "../processed/peaks/"
metadata_dir <- "../../reference/metadata/"
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"
counts_dir <- "../processed/counts/featcounts/"
out_dir <- "../processed/plots/Figure3C_piwi_peaks_feature_overlap_stacked/"
dir.create(out_dir, showWarnings = F)

### Files ###
TE_list_file <- "dmel_TE_list_table.txt"
feature_counts_file <- "DBCC030A1_mappedtodmel-all-chromosome-r6.61_featcounts_repeat_chip.txt"

### Open Files ###
TE_list_tab <- fread(file.path(anno_dir ,TE_list_file))
feat_count_tab <- fread(file.path(counts_dir, feature_counts_file))[Geneid %in% TE_list_tab$TE]
setnames(feat_count_tab, "Geneid", "TE")
feat_length_tab <- merge(feat_count_tab, TE_list_tab, by = "TE")
feat_length_tab[, c(2, 3, 4, 5, 7,10) := NULL]
fam_leng_sums <- feat_length_tab[, .(Total_Length = sum(Length.x, na.rm = TRUE)), by = Family]
setnames(fam_leng_sums, "Family", "feature")
## Variables

genotypes <- c(
  "Adar_emb_st5_H3K9me3",
  "Add_emb_st5_H3K9me3",
  "Ago2_emb_st5_H3K9me3",
  "Blank_emb_st5_H3K9me3",
  "CG1229_emb_st5_H3K9me3",
  "CG12769_emb_st5_H3K9me3",
  "CG14438_emb_st5_H3K9me3",
  "CG2127_emb_st5_H3K9me3",
  "CanS_emb_st4_H3K9me3",
  "CanS_emb_st5_H3K9me3",
  "Chn_emb_st5_H3K9me3",
  "Crol_emb_st5_H3K9me3",
  "DI_emb_st5_H3K9me3",
  "Fk506_emb_st5_H3K9me3",
  "G9a_emb_st5_H3K9me3",
  "GL00363_emb_st5_H3K9me3",
  "HP1a_emb_st4_H3K9me3",
  "HP1a_emb_st4_H3",
  "HP1a_emb_st5_H3K9me3",
  "Hnf4_emb_st5_H3K9me3",
  "MTA-like_emb_st5_H3K9me3",
  "Orc2_emb_st5_H3K9me3",
  "Su_var_3_9_emb_st5_H3K9me3",
  "TopII_emb_st5_H3K9me3",
  "Trl_emb_st5_H3K9me3",
  "bon_emb_st5_H3K9me3",
  "control_master_emb_st4_H3K9me3",
  "control_master_emb_st5_H3K9me3",
  "egg_emb_st5_H3K9me3",
  "fl_2_emb_st5_H3K9me3",
  "jmu_emb_st5_H3K9me3",
  "nos_emb_st4_H3K9me3",
  "nos_emb_st4_H3",
  "nos_emb_st5_H3K9me3",
  "piwi_emb_st4_H3K9me3",
  "piwi_emb_st4_H3",
  "piwi_emb_st5_H3K9me3",
  "piwi_no_driver_emb_st4_H3K9me3",
  "piwi_no_driver_emb_st5_H3K9me3"
)

# Initialize a single data.table to hold all data
master_tab <- data.table()
peak_tab_master <- data.table(TE = TE_list_tab$TE)
j <- 2
for (j in seq_along(genotypes)) {
  geno <- genotypes[j]
  print(geno)
  peaks_geno_dir <- file.path(paste0(peaks_dir, geno,"_narrow"))
  peak_files <- list.files(peaks_geno_dir, pattern = "_narrow_peaks.narrowPeak") %>%
    grep(pattern = "summit.bed", invert = T, value = T) %>%
    grep(pattern = "_merged_", invert = T, value = T)

  TE_class_overlap_file <- list.files(path = peaks_geno_dir, pattern = "_narrow_peaks_TE_fam_assigned.bed")
  TE_class_overlap_tab <- fread(file.path(peaks_geno_dir, TE_class_overlap_file))
  TE_class_counts <- TE_class_overlap_tab[, .(num_peaks = .N), by = .(feature = V13)]
  TE_class_counts[, genotype := geno]
  setcolorder(TE_class_counts, c("genotype", "feature", "num_peaks"))
  master_tab <- rbind(master_tab, TE_class_counts)

  # TE_fam_counts <- TE_class_overlap_tab[, .(num_peaks = .N), by = .(feature = V14)]
  # TE_fam_counts[, genotype := geno]
  # setcolorder(TE_fam_counts, c("genotype", "feature", "num_peaks"))
  # TE_fam_counts_final <- merge(TE_fam_counts, fam_leng_sums, by = "feature")
  # TE_fam_counts_file <- paste0("TE_fam_peak_counts_", geno, ".txt")

  # fwrite(TE_fam_counts_final, file.path(tables_dir, TE_fam_counts_file), sep = "\t", col.names = T)

  TE_subfam_counts <- TE_class_overlap_tab[, .(num_peaks = .N), by = .(TE = V10)]
  TE_subfam_counts[, genotype := geno]
  setcolorder(TE_subfam_counts, c("genotype", "TE", "num_peaks"))
  TE_subfam_counts_final <- merge(TE_list_tab, TE_subfam_counts,  by = "TE")

  peak_master_geno <- TE_subfam_counts[,-1]
  setnames(peak_master_geno, "num_peaks", geno)
  peak_tab_master <-  merge(peak_tab_master, peak_master_geno, by = "TE", all.x = T)

  TE_subfam_counts_file <- paste0("TE_subfam_peak_counts_", geno, ".txt")

  fwrite(TE_subfam_counts_final, file.path(tables_dir, TE_subfam_counts_file), sep = "\t", col.names = T)

}

