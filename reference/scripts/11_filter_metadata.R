# Filter sample metadata
# Organized from: raw/scripts/processing_data/filter_metadata.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)

### Directories ###
metadata_dir <- "../../reference/metadata/"

### Files ###
chip_meta_file <- "piwi_metadata_chip_flybase.tsv"
rna_meta_file <- "piwi_metadata_RNA.tsv"

### Open Files ###
chip_meta <- fread(file.path(metadata_dir, chip_meta_file))
rna_meta <- fread(file.path(metadata_dir, rna_meta_file))

filter_genotypes <- c("nos", "piwi", "HP1a", "CanS", "piwi_no_driver",
                      "CG14438", "bon", "Add")

### Filter metadata table ###
filtered_chip_meta <- chip_meta[RNAi %in%  filter_genotypes][,Genome := "dmel_transposon_sequence_set" ]

chip_meta_file_out <- "piwi_metadata_chip_TE_con_set.tsv"
fwrite(filtered_chip_meta, file = file.path(metadata_dir, chip_meta_file_out), sep = "\t", col.names = T)

filtered_rna_meta <- rna_meta[,TE_consensus :=  "dmel_transposon_sequence_set_dmel-all-chromosome-r6.61_masked"]

rna_meta_file_out <- "piwi_metadata_RNA_TEcon.tsv"
fwrite(filtered_rna_meta, file = file.path(metadata_dir, rna_meta_file_out), sep = "\t", col.names = T)

