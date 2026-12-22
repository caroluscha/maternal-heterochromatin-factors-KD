# TE coverage from input DNA
# Organized from: raw/piwi_chip/scripts/processing_data/get_TE_dna_cov.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)

### Directories ###
input_dir <- "../processed/counts/featcounts/"
metadata_dir <- "../../reference/metadata/"
tables_dir <- "../../reference/tables/"
anno_dir <- "../../reference/annotations/"

### Files ###
input_files <- list.files(input_dir, "_featcounts_repeat_chip.txt") %>%
  grep(pattern = "summary", value = T, invert = T)
metadata_file <- "piwi_metadata_chip_flybase.tsv"
med_cov_file <- "all_spike_median_cov_100kb.txt"
TE_list_file <- "dmel_TE_list_table.txt"

### Open Files ###
metadata_tab <- fread(file.path(metadata_dir, metadata_file))
med_cov_tab <- fread(file.path(tables_dir, med_cov_file))
TE_list_tab <- fread(file.path(anno_dir, TE_list_file))

med_cov_tab <- med_cov_tab[, library := sub("_mappedto.*", "", file)]
TE_list <- TE_list_tab[[1]]
genotypes <- c("nos", "piwi", "piwi_no_driver", "CanS")
TE_avg_cov_tab <- fread(file.path(input_dir, input_files[1]))[Geneid %in% TE_list][,"Geneid"]
setnames(TE_avg_cov_tab, "Geneid", "TE")
i <- 1
for (i in seq_along(genotypes)) {
  geno <- genotypes[i]
  geno_colname <- paste0(geno,"_TE_cov")
  geno_meta <- metadata_tab[RNAi == geno]
  TE_norm_cov_tab <- data.table()
  j <- 1
  for (j in seq_along(geno_meta$Input)) {
    input_lib <- geno_meta$Input[j]
    input_file <- grep(input_lib, input_files, value = T)
    TE_counts <- fread(file.path(input_dir, input_file))[Geneid %in% TE_list]
    TE_cal_tab <- data.table(TE = TE_counts[[1]],
                             counts = TE_counts[[7]])
    TE_cal_tab <- merge(TE_list_tab, TE_cal_tab, by = "TE")
    TE_cal_tab[, TE := factor(TE, levels = TE_avg_cov_tab$TE)]
    setorder(TE_cal_tab, "TE")
    med_cov <- as.numeric(med_cov_tab[library == input_lib, median_cov])

    TE_norm_cov_tab[, (input_lib) := (TE_cal_tab$counts * 150) / (TE_cal_tab$Length * med_cov)]

    }
  cov_avg <- rowMeans(TE_norm_cov_tab)
  TE_avg_cov_tab[,(geno_colname) := cov_avg]
}

out_TE_cov_file <- "TE_copy_est_embryos_only.txt"
fwrite(TE_avg_cov_tab, file.path(tables_dir, out_TE_cov_file), sep = "\t", col.names = T)

