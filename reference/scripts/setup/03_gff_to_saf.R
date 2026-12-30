# GFF / BED to SAF for featureCounts
# Organized from: raw/scripts/processing_data/gff2saf.R
# STATUS: reviewed (Dec 30, 2026)
# Run from reference/scripts/setup/
# Input:  ../../annotations/dmel-all-r6.61_gene.gff (setup 01)
#         ../../annotations/dmel-all-chromosome-r6.61.fasta_rm.bed (setup 01b)
# Output: ../../annotations/dmel-all-r6.61_gene.saf -> RNA-seq 04, small RNA 09a
#         ../../annotations/dmel-all-chromosome-r6.61.fasta_rm.saf -> ChIP 05a (both papers), RNA-seq 04, small RNA 09a
library(dplyr)
library(data.table)

### directories
anno_dir <- "../../annotations/"

### files
gene_gff_files <- list.files(path = anno_dir, pattern = "dmel-all-r6.61_gene.gff")
rep_gff_files <- list.files(path = anno_dir, pattern = "dmel-all-chromosome-r6.61.fasta_rm.bed")
for (i in 1:length(gene_gff_files)) {
  gff_file <- gene_gff_files[i]
  gff <- fread(file = file.path(anno_dir, gff_file))
  saf_out <- sub(x = gff_file, pattern = "gff", replacement = "saf")

  gene_names <- sub(x = gff$V9, pattern = ".*Name=", replacement = "") %>% sub(pattern = ";.*", replacement = "")
  saf <- data.table(GeneID = gene_names,
                    Chr	= gff$V1,
                    Start	= gff$V4,
                    End	= gff$V5,
                    Strand = gff$V7)
  fwrite(file = paste0(anno_dir, saf_out), x = saf, sep = "\t", row.names = F, col.names = T, quote = F )
}
for (j in 1:length(rep_gff_files)) {
  gff_file <- rep_gff_files[j]
  gff <- fread(file = file.path(anno_dir, gff_file))
  saf_out <- sub(x = gff_file, pattern = "bed", replacement = "saf")

  # Start is the BED start (0-based) as in the original, so each repeat starts 1 bp early in the SAF (1-based)
  saf <- data.table(GeneID = gff$V4,
                    Chr	= gff$V1,
                    Start	= gff$V2,
                    End	= gff$V3,
                    Strand = gff$V6)
  fwrite(file = paste0(anno_dir, saf_out), x = saf, sep = "\t", row.names = F, col.names = T, quote = F )
}
