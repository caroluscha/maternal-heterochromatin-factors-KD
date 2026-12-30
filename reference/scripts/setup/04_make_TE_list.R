# TE list table: TE name, family, class and consensus length for each TE in the FlyBase TE consensus set
# Organized from: raw/scripts/processing_data/make_TE_list.R
# STATUS: reviewed (Dec 30, 2026)
# Run from reference/scripts/setup/
# Input:  ../../annotations/dmel_transposon_sequence_set.fasta.fai (setup 00; names are <TE>#<Class>/<Family>)
# Output: ../../annotations/dmel_TE_list_table.txt -> TE filtering in RNA-seq / small RNA / ChIP steps, integrative 01, TE class side bars and TE figures
library(data.table)
library(dplyr)

### Directories ###
anno_dir <- "../../annotations/"

### Files ###
fai_file <- "dmel_transposon_sequence_set.fasta.fai"

### Open files ###
fai <- fread(file.path(anno_dir, fai_file))

TE_fam <- sub(".*/","",fai$V1)
TE_class <- sub("/.*","",fai$V1) %>%
  sub(pattern = ".*#",replacement = "")
TE_name <- sub("/.*","",fai$V1) %>%
  sub(pattern = "#.*",replacement = "")

TE_tab <- data.table(TE = TE_name,
                     Family = TE_fam,
                     Class = TE_class,
                     Length = fai$V2)

out_file <- "dmel_TE_list_table.txt"
fwrite(TE_tab, file.path(anno_dir, out_file), sep = "\t", col.names = T)
