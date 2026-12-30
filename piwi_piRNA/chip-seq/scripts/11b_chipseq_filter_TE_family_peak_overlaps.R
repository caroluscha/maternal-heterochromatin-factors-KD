# Filter TE family / peak overlaps
# Organized from: raw/piwi_chip/scripts/processing_data/filter_TE_fam_peaks_overlap.R
# STATUS: reviewed (Dec 30, 2026)
library(dplyr)
library(data.table)



### Directories ###
peaks_dir <- "../processed/peaks/"
metadata_dir <- "../../../reference/metadata/"
anno_dir <- "../../../reference/annotations/"

### Files ###
TE_list_file <- "dmel_TE_list_table.txt"

### Open Files ###
TE_list_tab <- fread(file.path(anno_dir ,TE_list_file))
metadata_tab <- fread(file.path(metadata_dir, "piwi_metadata_chip_flybase.tsv"))
peaks_genotypes <- sort(unique(metadata_tab$Condition))   # every condition in the sheet
peaks_genotypes <- c(peaks_genotypes, "control_master_emb_st4_H3K9me3", "control_master_emb_st5_H3K9me3")   # control master peaks (09b; integrative 01)
TE_fam_list <- unique(TE_list_tab$Family)

i <- 1

for (i in seq_along(peaks_genotypes)) {
  peak_geno <- peaks_genotypes[i]
  peaks_geno_dir <- paste0(peaks_dir,peak_geno,"_narrow/")
  print(paste0("Starting peak overlap consolidation for ", peak_geno))

  TE_overlap_peak_master_tab <- data.table()
  j <- 2
  for (j in seq_along(TE_fam_list)) {
    TE_fam <- TE_fam_list[j]
    print(TE_fam)
    TE_fam_overlap_file <- list.files(path = peaks_geno_dir, pattern = paste0("_",TE_fam,"_"))

    if (length(TE_fam_overlap_file) == 0) {
      message("File for ", TE_fam, "not found. Skipping...")
      next
    }

    TE_fam_overlap_tab <- fread(file.path(peaks_geno_dir, TE_fam_overlap_file))

    if (nrow(TE_fam_overlap_tab) == 0) {
      message("File empty for ", TE_fam, ". Skipping...")
      next
    }

    TE_overlap_peak_master_tab <- rbind(TE_overlap_peak_master_tab, TE_fam_overlap_tab)

  }
  peak_id_col <- "V4"
  dist_col <- names(TE_overlap_peak_master_tab)[ncol(TE_overlap_peak_master_tab)]
  TE_overlap_peak_master_tab[, te_length := V9 - V8]
  setorderv(TE_overlap_peak_master_tab, cols = c(peak_id_col, dist_col, "te_length"), order = c(1, 1, 1))
  unique_peaks <- unique(TE_overlap_peak_master_tab, by = "V4")

  TE_peaks_overlap_final_file <- paste0(peak_geno,"_narrow_peaks_TE_fam_assigned.bed")
  fwrite(unique_peaks, file = file.path(peaks_geno_dir, TE_peaks_overlap_final_file), sep = "\t", col.names = F)

}

