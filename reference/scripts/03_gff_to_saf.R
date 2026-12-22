# GFF to SAF for featureCounts
# Organized from: raw/scripts/processing_data/gff2saf.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(dplyr)
library(data.table)
library(stringr)

### directories
anno_dir <- "../../reference/annotations/"

### files
#gff_files <- list.files(path = saf_dir, pattern = "_TE_only.gff") %>%  grep(pattern = "Tcon", invert = T, value = T)
#gff_files <- list.files(path = saf_dir, pattern = "_TE.gff")
gene_gff_files <- list.files(path = anno_dir, pattern = "dmel-all-r6.61_gene.gff")
rep_gff_files <- list.files(path = anno_dir, pattern = "dmel-all-chromosome-r6.61.fasta_rm.bed")
i <- 1
for (i in 1:length(gene_gff_files)) {
  gff_file <- gene_gff_files[i]
  gff <- fread(file = file.path(anno_dir, gff_file))
  saf_out <- sub(x = gff_file, pattern = "gff", replacement = "saf")

  gene_names <- sub(x = gff$V9, pattern = ".*Name=", replacement = "") %>% sub(pattern = ";.*", replacement = "")
  #TE_names <- gff$V10
  saf <- data.table(GeneID = gene_names,
                    Chr	= gff$V1,
                    Start	= gff$V4,
                    End	= gff$V5,
                    Strand = gff$V7)
  fwrite(file = paste0(anno_dir, saf_out), x = saf, sep = "\t", row.names = F, col.names = T, quote = F )
}
j <- 1
for (j in 1:length(rep_gff_files)) {
  gff_file <- rep_gff_files[j]
  gff <- fread(file = file.path(anno_dir, gff_file))
  saf_out <- sub(x = gff_file, pattern = "bed", replacement = "saf")

  saf <- data.table(GeneID = gff$V4,
                    Chr	= gff$V1,
                    Start	= gff$V2,
                    End	= gff$V3,
                    Strand = gff$V6)
  fwrite(file = paste0(anno_dir, saf_out), x = saf, sep = "\t", row.names = F, col.names = T, quote = F )
}
