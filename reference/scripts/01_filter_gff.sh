#!/bin/bash
# Filter FlyBase GFF annotations
# Organized from: raw/scripts/processing_data/filter_gff.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=make_anno
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

anno_dir=$(readlink -f ../../reference/annotations)

#full gff3 file for dmel 6.61
gff=dmel-all-r6.61.gff
gff_path="$anno_dir/$gff"

out_gff="dmel-all-r6.61_exon.gff"
out_bed="dmel-all-r6.61_exon.bed"

outs_bed_path="$anno_dir/$out_bed"

outs_gff_path="$anno_dir/$out_gff"

awk '$3 == "exon"' $gff_path > $outs_gff_path

gff2bed < $outs_gff_path > $outs_bed_path
