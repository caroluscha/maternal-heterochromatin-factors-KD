# Enrichment in high vs low repeat windows
# Organized from: raw/piwi_chip/scripts/processing_data/get_enrich_rep_windows.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)

### Directories ###
metadata_dir <- "../../reference/metadata/"
enrich_dir <- "../processed/enrich/100kb/"
repeatlib_dir <- "../../../processed/files/repeat_libraries/"
out_dir <- "../../reference/tables/"

### File names ###
metadata_file <- "piwi_metadata_chip.tsv"
enrich_files <- list.files(path = enrich_dir, pattern = "_100kb.enrich4")
out_file <- "hilo_repeatfrac_100kb_enrich4.tsv"

### Open tables ###
metadata_tab <- fread(file.path(metadata_dir, metadata_file))

### Define global variables ###
fracrep_tab <- data.table()
wind_size <- "100kb"

i <- 4
for (i in 1:nrow(metadata_tab)) {
  chip_lib <- metadata_tab$ChIP[i]

  target_genome <- metadata_tab$Genome[i]
  spike_genome <- metadata_tab$`Spike-in`[i]

  tar_chip_enr_file <- grep(pattern = chip_lib, x = enrich_files, value = T) %>%
    grep(pattern = target_genome, value = T)
  spike_chip_enr_file <- grep(pattern = chip_lib, x = enrich_files, value = T) %>%
    grep(pattern = spike_genome, value = T)

  tar_chip_enr <- fread(file.path(enrich_dir, tar_chip_enr_file))[,wind_id := paste(V1, V2, V3, sep = "_")]
  spike_chip_enr <- fread(file.path(enrich_dir, spike_chip_enr_file))[,wind_id := paste(V1, V2, V3, sep = "_")]

  repeatlib_dir_tar <- paste0(repeatlib_dir, "dmel_repeats/", target_genome, ".RM/")

  if (spike_genome == "dalbomicans_03") {
    repeatlib_dir_spike <- paste0(repeatlib_dir, "nasuta_group/", spike_genome, ".RM/")
  }
  if (spike_genome == "D.miranda_PacBio2.1") {
    repeatlib_dir_spike <- paste0(repeatlib_dir, "dmir_repeats/", spike_genome, ".RM/")
  }

  tar_fracrep <- fread(paste0(repeatlib_dir_tar, target_genome, "_", wind_size, "_repeatfrac.bed"))[,wind_id := paste(V1, V2, V3, sep = "_")]
  spike_fracrep <- fread(paste0(repeatlib_dir_spike, spike_genome, "_",wind_size, "_repeatfrac.bed"))[,wind_id := paste(V1, V2, V3, sep = "_")]

  tar_high_fracrep <- tar_fracrep[V7 >= 0.5]
  tar_low_fracrep <- tar_fracrep[V7 < 0.5]
  spike_high_fracrep <- spike_fracrep[V7 >= 0.5]
  spike_low_fracrep <- spike_fracrep[V7 < 0.5]

  tar_chip_enr_hifrac <- tar_chip_enr[wind_id %in% tar_high_fracrep$wind_id]
  tar_chip_enr_lofrac <- tar_chip_enr[wind_id %in% tar_low_fracrep$wind_id]
  spike_chip_enr_hifrac <- spike_chip_enr[wind_id %in% spike_high_fracrep$wind_id]
  spike_chip_enr_lofrac <- spike_chip_enr[wind_id %in% spike_low_fracrep$wind_id]

  tar_enr_hifrac_med <- median(tar_chip_enr_hifrac$V4)
  tar_enr_lofrac_med <- median(tar_chip_enr_lofrac$V4)
  tar_enr_hifrac_mean <- mean(tar_chip_enr_hifrac$V4)
  tar_enr_lofrac_mean <- mean(tar_chip_enr_lofrac$V4)

  spike_enr_hifrac_med <- median(spike_chip_enr_hifrac$V4)
  spike_enr_lofrac_med <- median(spike_chip_enr_lofrac$V4)
  spike_enr_hifrac_mean <- mean(spike_chip_enr_hifrac$V4)
  spike_enr_lofrac_mean <- mean(spike_chip_enr_lofrac$V4)

  tar_enr_hilofrac_med_ratio <- tar_enr_hifrac_med - tar_enr_lofrac_med
  spike_enr_hilofrac_med_ratio <- spike_enr_hifrac_med - spike_enr_lofrac_med

  fracrep_tab <- rbind(fracrep_tab, data.table(
    Library = chip_lib,
    target_hirepfrac_median_enrich = tar_enr_hifrac_med,
    target_hirepfrac_mean_enrich = tar_enr_hifrac_mean,
    target_lorepfrac_median_enrich = tar_enr_lofrac_med,
    target_lorepfrac_mean_enrich = tar_enr_lofrac_mean,
    target_hilorepfrac_ratio = tar_enr_hilofrac_med_ratio,
    spike_hirepfrac_median_enrich = spike_enr_hifrac_med,
    spike_hirepfrac_mean_enrich = spike_enr_hifrac_mean,
    spike_lorepfrac_median_enrich = spike_enr_lofrac_med,
    spike_lorepfrac_mean_enrich = spike_enr_lofrac_mean,
    spike_hilorepfrac_ratio = spike_enr_hilofrac_med_ratio

  ))

}

fwrite(fracrep_tab, file = file.path(out_dir, out_file), sep = "\t")

