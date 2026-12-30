# miRNA SAF annotation: one feature per mature miRNA (whole sequence, + strand)
# Run from reference/scripts/setup/
# Input:  ../../annotations/dmel_mature_DNA.fasta.fai
# Output: ../../annotations/dmel_mature_DNA.fasta.saf (-> small RNA 09a miRNA counts)
# Organized from: raw/piwi_small_RNA/scripts/processing_data/make_mirna_saf.R
# STATUS: reviewed (Dec 30, 2026)
library(data.table)

mirna_fai_path <- "../../annotations/dmel_mature_DNA.fasta.fai"
mirna_saf_path <- "../../annotations/dmel_mature_DNA.fasta.saf"

mirna_fai <- fread(file.path(mirna_fai_path))

mirna_saf <- data.table(GeneID = mirna_fai$V1,
                        Chr = mirna_fai$V1,
                        Start = 0,
                        End = mirna_fai$V2,
                        Strand = "+")
fwrite(mirna_saf, file.path(mirna_saf_path), sep = "\t", col.names = T)
