# Filter feature BEDs
# Organized from: raw/scripts/processing_data/feature_bed_filter.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)

### Directories ###

rep_dir <- "../../../files/repeat_libraries/dmel_repeats/dmel-all-chromosome-r6.61_dmel_Repbase_19.06_DM_7-8-16.RM/"
anno_bed_dir <- "../../reference/annotations/"
out_anno_bed_dir <- "../../reference/annotations/feature_beds/"

### Files ###

rep_gff_file <- "dmel-all-chromosome-r6.61.fasta.out.gff"
satel_list_file <- "dmel_satel_list.txt"
simp_rep_list_file <- "dmel_simp_rep_list.txt"

### Open Files ###
rep_gff <- as.data.table(read.table(file.path(rep_dir, rep_gff_file), comment.char="#"))
satel_list <- fread(file.path(anno_bed_dir, satel_list_file))[[1]]
simp_rep_list <- fread(file.path(anno_bed_dir, simp_rep_list_file))[[1]]

rep_names <- sub("Motif:", "", rep_gff$V10)

saf_out <- data.table(GeneID = rep_names,
                             Chr	= rep_gff$V1,
                             Start	= rep_gff$V4,
                             End	= rep_gff$V5,
                             Strand = rep_gff$V7)

saf_out_file <- "dmel-all-chromosome-r6.61_dmel_Repbase.saf"
fwrite(saf_out, file.path(anno_bed_dir, saf_out_file), col.names = T, sep = "\t")

bed_out <- data.table(Chr	= rep_gff$V1,
                      Start	= rep_gff$V4,
                      End	= rep_gff$V5,
                      GeneID = rep_names,
                      score = ".",
                      Strand = rep_gff$V7)

bed_out_file <- "dmel-all-chromosome-r6.61_dmel_Repbase.bed"
fwrite(bed_out, file.path(anno_bed_dir, bed_out_file), col.names = F, sep = "\t")

satel_bed <- bed_out[GeneID %in% satel_list]
satel_bed_out_file <- "dmel-all-chromosome-r6.61_dmel_Repbase_satel_only.bed"
fwrite(satel_bed, file.path(out_anno_bed_dir, satel_bed_out_file), col.names = F, sep = "\t")

simp_rep_bed <- bed_out[GeneID %in% simp_rep_list]
simp_rep_bed_out_file <- "dmel-all-chromosome-r6.61_dmel_Repbase_simp_rep_only.bed"
fwrite(simp_rep_bed, file.path(out_anno_bed_dir, simp_rep_bed_out_file), col.names = F, sep = "\t")

