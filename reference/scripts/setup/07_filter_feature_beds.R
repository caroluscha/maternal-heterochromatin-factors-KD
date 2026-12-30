# Satellite and simple-repeat BEDs from the RepeatMasker run with the Repbase D. melanogaster library
# Organized from: raw/scripts/processing_data/feature_bed_filter.R
# STATUS: reviewed (Dec 30, 2026)
# Run from reference/scripts/setup/
# Input:  ../../annotations/dmel-all-chromosome-r6.61_dmel_Repbase_19.06_DM_7-8-16.RM/dmel-all-chromosome-r6.61.fasta.out.gff (RepeatMasker, Repbase 19.06 DM library)
#         ../../annotations/dmel_satel_list.txt, dmel_simp_rep_list.txt (repeat names counted as satellites / simple repeats)
# Output: ../../annotations/feature_beds/dmel-all-chromosome-r6.61_dmel_Repbase_satel_only.bed -> ChIP feature split (both papers), small RNA 06, setup 08
#         ../../annotations/feature_beds/dmel-all-chromosome-r6.61_dmel_Repbase_simp_rep_only.bed -> setup 08
library(data.table)

### Directories ###

rep_dir <- "../../annotations/dmel-all-chromosome-r6.61_dmel_Repbase_19.06_DM_7-8-16.RM/"
anno_bed_dir <- "../../annotations/"
out_anno_bed_dir <- "../../annotations/feature_beds/"

### Files ###

rep_gff_file <- "dmel-all-chromosome-r6.61.fasta.out.gff"
satel_list_file <- "dmel_satel_list.txt"
simp_rep_list_file <- "dmel_simp_rep_list.txt"

### Open Files ###
rep_gff <- as.data.table(read.table(file.path(rep_dir, rep_gff_file), comment.char="#"))
satel_list <- fread(file.path(anno_bed_dir, satel_list_file))[[1]]
simp_rep_list <- fread(file.path(anno_bed_dir, simp_rep_list_file))[[1]]

rep_names <- sub("Motif:", "", rep_gff$V10)

# Start is the GFF start (1-based) as in the original, so each hit starts 1 bp late in the BED (0-based)
bed_out <- data.table(Chr	= rep_gff$V1,
                      Start	= rep_gff$V4,
                      End	= rep_gff$V5,
                      GeneID = rep_names,
                      score = ".",
                      Strand = rep_gff$V7)

satel_bed <- bed_out[GeneID %in% satel_list]
satel_bed_out_file <- "dmel-all-chromosome-r6.61_dmel_Repbase_satel_only.bed"
fwrite(satel_bed, file.path(out_anno_bed_dir, satel_bed_out_file), col.names = F, sep = "\t")

simp_rep_bed <- bed_out[GeneID %in% simp_rep_list]
simp_rep_bed_out_file <- "dmel-all-chromosome-r6.61_dmel_Repbase_simp_rep_only.bed"
fwrite(simp_rep_bed, file.path(out_anno_bed_dir, simp_rep_bed_out_file), col.names = F, sep = "\t")

