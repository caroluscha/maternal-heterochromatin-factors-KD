# SAF for the TE consensus: one feature per TE covering the whole consensus sequence (+ strand)
# Organized from: raw/scripts/processing_data/make_TEcon_SAF.R
# STATUS: reviewed (Dec 30, 2026)
# Run from reference/scripts/setup/
# Input:  ../../annotations/dmel_transposon_sequence_set.fasta.fai (setup 00)
# Output: ../../annotations/dmel_transposon_sequence_set.saf -> small RNA 09b (piRNA counts on the TE consensus)
library(dplyr)
library(data.table)

### Directories ###
anno_dir <- "../../annotations/"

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
