#!/bin/bash
# featureCounts of ChIP/input reads on repeats (RepeatMasker annotation)
# Organized from: raw/piwi_chip/scripts/processing_data/featcounts.sh
# STATUS: reviewed (Dec 29, 2026)
#Job name:
#SBATCH --job-name=featcounts
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=12
#SBATCH --time=100:00:00

# Run from piwi_piRNA/chip-seq/scripts/
# Input:  ../processed/genome_alignments/<lib>_mappedtodmel-all-chromosome-r6.61.sorted.bam from 03
#         ../../../reference/annotations/dmel-all-chromosome-r6.61.fasta_rm.saf
# Output: ../processed/featcounts/<lib>_mappedtodmel-all-chromosome-r6.61_featcounts_repeat_chip.txt
#         -> 05b/07a TE enrichment (Fig S2, S9-S10, S14), Fig 2C, 11c, TE copy number estimate (15)
# Multi-mapping and overlapping reads are counted as fractions (-M -O --fraction)

set -euo pipefail

bam_dir=../processed/genome_alignments
saf_rep=../../../reference/annotations/dmel-all-chromosome-r6.61.fasta_rm.saf
out_dir=../processed/featcounts
mkdir -p "$out_dir"

readarray -t sorted_bam < <(find "$bam_dir" -maxdepth 1 -type f -name "*_mappedtodmel-all-chromosome-r6.61.sorted.bam" -printf "%f\n")

for bam_file in "${sorted_bam[@]}"
do
    bam="${bam_dir}/${bam_file}"
    out_file_rep="${out_dir}/${bam_file/.sorted.bam/}_featcounts_repeat_chip.txt"
    echo "bam file: $bam -> $out_file_rep"
    featureCounts -p --countReadPairs -s 0 -M -O --fraction -F SAF -T 12 -a "$saf_rep" -o "$out_file_rep" "$bam"
done
