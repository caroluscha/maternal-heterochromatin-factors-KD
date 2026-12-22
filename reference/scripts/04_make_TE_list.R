# TE list table
# Organized from: raw/scripts/processing_data/make_TE_list.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)

### Directories ###
anno_dir <- "../../reference/annotations/"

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
