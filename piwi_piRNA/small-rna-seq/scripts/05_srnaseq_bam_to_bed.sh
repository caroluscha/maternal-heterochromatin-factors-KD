#!/bin/bash
# BAM to BED (bam2bed7)
# Organized from: raw/piwi_small_RNA/scripts/processing_data/bam2bed7_sbatch.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=bam2bed7
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --ntasks=4
#SBATCH --time=100:00:00

# Run from piwi_piRNA/small-rna-seq/scripts/
# Input:  ../processed/genome_alignments/<lib>_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61.sorted.bam (02)
# Output: ../processed/genome_alignments/<lib>_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61.sorted.bed (-> 06)

set -euo pipefail

bam2bed7=../../../helper_scripts/bam2bed7.sh

bam_dir=$(readlink -f ../processed/genome_alignments)
readarray -t bam_files < <(find "$bam_dir" -maxdepth 1 -type f -name "*_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61.sorted.bam")

parallel -j 4 "$bam2bed7" -i {} -o {.}.bed ::: "${bam_files[@]}"