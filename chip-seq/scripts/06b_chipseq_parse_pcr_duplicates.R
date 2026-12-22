# Parse PCR duplicate metrics
# Organized from: raw/piwi_chip/scripts/processing_data/parse_pcr_dups.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)

### Directories ###
metadata_dir <- "../../reference/metadata/"
pcr_dups_dir <- "../processed/mapped/bam_stats/"
tables_dir <- "../../reference/tables/"

### Files ###
metadata_file <- "piwi_metadata_chip.tsv"
pcr_dups_file <- "dup_summary.tsv"
out_pcrdups <- "pcrdups_summary.tsv"

### Open files ###
metadata_tab <- fread(file.path(metadata_dir, metadata_file))
pcr_dups_tab <- fread(file.path(pcr_dups_dir, pcr_dups_file))

pcr_dups_tab_dmel <- pcr_dups_tab[grepl("dmel", pcr_dups_tab[[1]])]
pcr_dups_tab_dmel <- pcr_dups_tab_dmel[, sample := sub("_mappedtodmel-all-chromosome-r6.61", "", pcr_dups_tab_dmel[[1]])]

pcr_dups_dmel_chip <- pcr_dups_tab_dmel[ sample %in% metadata_tab$ChIP][match(metadata_tab$ChIP, sample)][[2]]
pcr_dups_dmel_input <- pcr_dups_tab_dmel[ sample %in% metadata_tab$Input][match(metadata_tab$Input, sample)][[2]]

metadata_tab[,pcrdups_chip := pcr_dups_dmel_chip]
metadata_tab[,pcrdups_input := pcr_dups_dmel_input]

pcr_dups_tab_spike <- pcr_dups_tab[!grepl("dmel", pcr_dups_tab[[1]])]
pcr_dups_tab_spike <- pcr_dups_tab_spike[, sample := sub("_mappedto.*", "", pcr_dups_tab_dmel[[1]])]

pcr_dups_spike_chip <- pcr_dups_tab_spike[ sample %in% metadata_tab$ChIP][match(metadata_tab$ChIP, sample)][[2]]
pcr_dups_spike_input <- pcr_dups_tab_spike[ sample %in% metadata_tab$Input][match(metadata_tab$Input, sample)][[2]]

metadata_tab[,pcrdups_chip_spike := pcr_dups_spike_chip]
metadata_tab[,pcrdups_input_spike := pcr_dups_spike_input]

pcr_dup_tab_percent <- metadata_tab[, .(ChIP, Input, RNAi, `Spike-in`, Sample,
                                        pcrdups_chip, pcrdups_input,
                                        pcrdups_chip_spike, pcrdups_input_spike)]
fwrite(pcr_dup_tab_percent, file.path(tables_dir, out_pcrdups), sep = "\t")

