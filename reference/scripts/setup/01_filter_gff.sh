#!/bin/bash
# Filter FlyBase GFF annotations: keep exons, and gene lines
# Organized from: raw/scripts/processing_data/filter_gff.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=make_anno
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

# Run from reference/scripts/setup/
# Input:  ../../annotations/dmel-all-r6.61.gff (FlyBase r6.61, full GFF3)
# Output: ../../annotations/dmel-all-r6.61_exon.gff
#         ../../annotations/dmel-all-r6.61_exon.bed -> setup 08 ("exons" density) -> Fig 1A (both papers), piwi S3, screen 2D-E
#         ../../annotations/dmel-all-r6.61_gene.gff (gene lines) -> setup 03 (gene SAF)
# gff2bed is from BEDOPS

set -euo pipefail

anno_dir=$(readlink -f ../../annotations)

#full gff3 file for dmel 6.61
gff=dmel-all-r6.61.gff
gff_path="$anno_dir/$gff"

out_gff="dmel-all-r6.61_exon.gff"
out_bed="dmel-all-r6.61_exon.bed"
out_gene_gff="dmel-all-r6.61_gene.gff"
outs_gff_path="$anno_dir/$out_gff"
outs_bed_path="$anno_dir/$out_bed"

awk '$3 == "exon"' "$gff_path" > "$outs_gff_path"

gff2bed < "$outs_gff_path" > "$outs_bed_path"

awk '$3 == "gene"' "$gff_path" > "$anno_dir/$out_gene_gff"
