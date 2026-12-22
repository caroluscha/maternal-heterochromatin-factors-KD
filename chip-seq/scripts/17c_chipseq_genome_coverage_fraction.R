# QC: genome coverage fraction
# Organized from: raw/piwi_chip/scripts/processing_data/genome_coverage_frac.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)

### Directories ###
metadata_dir <- "../../reference/metadata/"
coverage_dir <- "../processed/counts/wholechr/"
out_dir <- "../../reference/tables/"

### File names ###
metadata_file <- "piwi_metadata_chip.tsv"
coverage_files <- list.files(path = coverage_dir, pattern = "_wholechr_sorted_covfrac.bed")
med_cov_target_file <- "dmel_chip_median_cov_100kb.txt"
med_cov_spike_file <- "all_spike_median_cov_100kb.txt"
out_file <- "frac_genome_cov2.tsv"

### Open tables ###
metadata_tab <- fread(file.path(metadata_dir, metadata_file))
med_cov_target_tab <- fread(file.path(out_dir, med_cov_target_file))
med_cov_spike_tab <- fread(file.path(out_dir, med_cov_spike_file))

frac_cov_tab <- data.table()

i <- 1
for (i in 1:nrow(metadata_tab)) {
  chip_lib <- paste0(metadata_tab$ChIP[i], "_")
  input_lib <- paste0(metadata_tab$Input[i], "_")
  print(chip_lib)

  target_genome <- metadata_tab$Genome[i]
  spike_genome <- metadata_tab$`Spike-in`[i]

  med_cov_target_chip <- med_cov_target_tab[[grep(chip_lib, x= med_cov_target_tab$file), 2]]
  med_cov_target_input <- med_cov_target_tab[[grep(input_lib, x= med_cov_target_tab$file), 2]]
  med_cov_target_chip_X <- med_cov_target_tab[[grep(chip_lib, x= med_cov_target_tab$file), 3]]
  med_cov_target_input_X <- med_cov_target_tab[[grep(input_lib, x= med_cov_target_tab$file), 3]]

  med_cov_spike_chip <- med_cov_spike_tab[[grep(chip_lib, x= med_cov_spike_tab$file), 2]]
  med_cov_spike_input <- med_cov_spike_tab[[grep(input_lib, x= med_cov_spike_tab$file), 2]]
  med_cov_spike_chip_X <- med_cov_spike_tab[[grep(chip_lib, x= med_cov_spike_tab$file), 3]]
  med_cov_spike_input_X <- med_cov_spike_tab[[grep(input_lib, x= med_cov_target_tab$file), 3]]

  target_chip_cov_file <- grep(pattern = chip_lib, x = coverage_files, value = T) %>%
    grep(pattern = target_genome, value = T)
  spike_chip_cov_file <- grep(pattern = chip_lib, x = coverage_files, value = T) %>%
    grep(pattern = spike_genome, value = T)
  target_input_cov_file <- grep(pattern = input_lib, x = coverage_files, value = T) %>%
    grep(pattern = target_genome, value = T)
  spike_input_cov_file <- grep(pattern = input_lib, x = coverage_files, value = T) %>%
    grep(pattern = spike_genome, value = T)

  target_chip_cov <- fread(file.path(coverage_dir, target_chip_cov_file))
  spike_chip_cov <- fread(file.path(coverage_dir, spike_chip_cov_file))
  target_input_cov <- fread(file.path(coverage_dir, target_input_cov_file))
  spike_input_cov <- fread(file.path(coverage_dir, spike_input_cov_file))

  target_chip_cov_frac <- sum(target_chip_cov$V5) / sum(target_chip_cov$V3)
  target_input_cov_frac <- sum(target_input_cov$V5) / sum(target_input_cov$V3)
  spike_chip_cov_frac <- sum(spike_chip_cov$V5) / sum(spike_chip_cov$V3)
  spike_input_cov_frac <- sum(spike_input_cov$V5) / sum(spike_input_cov$V3)

  frac_cov_tab <- rbind(frac_cov_tab, data.table(
    ChIP = chip_lib,
    Input = input_lib,
    target_chip_med_cov_auto = med_cov_target_chip,
    target_input_med_cov_auto =  med_cov_target_input,
    target_chip_med_cov_X =  med_cov_target_chip_X,
    target_input_med_cov_X = med_cov_target_input_X,

    spike_chip_med_cov_auto = med_cov_spike_chip,
    spike_input_med_cov_auto =  med_cov_spike_input,
    spike_chip_med_cov_X =  med_cov_spike_chip_X,
    spike_input_med_cov_X = med_cov_spike_input_X,

    target_chip_cov_frac = target_chip_cov_frac,
    target_input_cov_frac = target_input_cov_frac,
    spike_chip_cov_frac = spike_chip_cov_frac,
    spike_input_cov_frac = spike_input_cov_frac
  ))

}

fwrite(frac_cov_tab, file = file.path(out_dir, out_file), sep = "\t")
