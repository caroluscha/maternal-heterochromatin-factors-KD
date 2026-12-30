#!/bin/bash
# featureCounts on genes and repeats (RepeatMasker TEs) from the STAR genome alignments
# Organized from: raw/piwi_RNA/scripts/processing_data/featcounts.sh
# STATUS: reviewed (Dec 30, 2026)
#Job name:
#SBATCH --job-name=featcounts
#SBATCH --ntasks=24
#SBATCH --time=100:00:00
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account

# Run from piwi_piRNA/rna-seq/scripts/
# Reverse-stranded library: genes and repeats counted on the minus strand (-s 2); repeats allow multimappers and overlaps (-M -O --fraction)
# Input:  ../processed/genome_alignments/<lib>_mappedtodmel-all-chromosome-r6.61_Aligned.sortedByCoord.out.bam (02)
#         ../../../reference/annotations/dmel-all-r6.61_gene.saf, dmel-all-chromosome-r6.61.fasta_rm.saf
# Output: ../processed/featcounts/<lib>_mappedtodmel-all-chromosome-r6.61_gene_featcounts_star_minus_strand.txt   -> 06a, 07a/b
#         ../processed/featcounts/<lib>_mappedtodmel-all-chromosome-r6.61_repeat_featcounts_star_minus_strand.txt -> 06a, 07a/b, integrative 01

set -euo pipefail

bam_dir=$(readlink -f "../processed/genome_alignments")
saf_dir=$(readlink -f "../../../reference/annotations")
mkdir -p "../processed/featcounts"
out_dir=$(readlink -f "../processed/featcounts")

saf_gene="${saf_dir}/dmel-all-r6.61_gene.saf"
saf_rep="${saf_dir}/dmel-all-chromosome-r6.61.fasta_rm.saf"

readarray -t sorted_bam < <(find "${bam_dir}" -maxdepth 1 -type f -name "*_mappedtodmel-all-chromosome-r6.61_Aligned.sortedByCoord.out.bam" -printf "%f\n")

for bam_file in "${sorted_bam[@]}"
do
    bam="${bam_dir}/${bam_file}"
    out="${bam_file/_Aligned.sortedByCoord.out.bam/}"
    out_file_gene="${out_dir}/${out}_gene_featcounts_star_minus_strand.txt"
    out_file_rep="${out_dir}/${out}_repeat_featcounts_star_minus_strand.txt"
    echo ""
    echo "bam file: $bam"
    echo "gene output file: $out_file_gene"
    echo "repeat output file: $out_file_rep"

    featureCounts -p --countReadPairs -s 2 -F SAF -T 12 -a "$saf_gene" -o "$out_file_gene" "$bam"                     # genes
    featureCounts -p --countReadPairs -s 2 -M -O --fraction -F SAF -T 12 -a "$saf_rep" -o "$out_file_rep" "$bam"     # repeats
done
