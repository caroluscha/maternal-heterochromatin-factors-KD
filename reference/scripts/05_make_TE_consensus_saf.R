# SAF for the TE consensus
# Organized from: raw/scripts/processing_data/make_TEcon_SAF.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)

### Directories ###
anno_dir <- "../../reference/annotations/"

### Files ###
fai_file <- "dmel_transposon_sequence_set.fasta.fai"

### Open Files ###
fai_tab <- fread(file.path(anno_dir, fai_file))

### Make SAF file for TE consensus sequence ###
TE_list <- sub("#.*", "", fai_tab$V1)
saf_tab <- data.table(Geneid = TE_list,
                      Chr = fai_tab$V1,
                      Start = 1,
                      End = fai_tab$V2,
                      Strand = "+")
saf_out <- "dmel_transposon_sequence_set.saf"
fwrite(saf_tab, file.path(anno_dir, saf_out), sep = "\t", col.names = T)
