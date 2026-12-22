# miRNA SAF annotation
# Organized from: raw/piwi_small_RNA/scripts/processing_data/make_mirna_saf.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)

mirna_fai_path <- "../../../processed/files/miRNA/dmel_mature_DNA.fasta.fai"
mirna_saf_path <- "../../../processed/files/miRNA/dmel_mature_DNA.fasta.saf"

mirna_fai <- fread(file.path(mirna_fai_path))

mirna_saf <- data.table(GeneID = mirna_fai$V1,
                        Chr = mirna_fai$V1,
                        Start = 0,
                        End = mirna_fai$V2,
                        Strand = "+")
fwrite(mirna_saf, file.path(mirna_saf_path), sep = "\t", col.names = T)
