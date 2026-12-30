#!/bin/bash
# Keep reads of piRNA length (23-30 nt) from the TE consensus and D. mel genome mappings
# Organized from: raw/piwi_small_RNA/scripts/processing_data/filter_bam_by_len.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=filter_reads
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

# Run from piwi_piRNA/small-rna-seq/scripts/
# Input:  ../processed/genome_alignments/<lib>_ncRNAfiltered_mappedtodmel_transposon_sequence_set.sorted.bam (02, TE consensus)
#         ../processed/genome_alignments/<lib>_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61.sorted.bam (02, genome)
# Output: same names with _23_30bp_filtered.sorted.bam
#           TE consensus -> 09b (TE-consensus counts), 09c (1bp coverage)
#           genome       -> 09a (repeat counts)

set -euo pipefail

### Directories ###
bam_dir=$(readlink -f "../processed/genome_alignments")

### File names ###
readarray -t bam_files < <(find "${bam_dir}" -maxdepth 1 -type f \
\( -name "*_ncRNAfiltered_mappedtodmel_transposon_sequence_set.sorted.bam" \
   -o -name "*_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61.sorted.bam" \) \
! -name "*_23_30bp_filtered*" \
! -name "*_21_22bp_filtered*" \
-printf "%f\n")

filter_bam_by_len () {

    file="${1}"
    dir="${2}"
    out_file="${file/.sorted.bam/_23_30bp_filtered.sorted.bam}"
    echo ""
    echo "bam directory: ${dir}"
    echo "bam file: ${file}"
    echo "output file: ${out_file}"

    samtools view -h "${dir}/${file}" | \
        awk -v MIN=23 -v MAX=30 'BEGIN {OFS="\t"}
            /^@/ {print; next}
            {seq_len = length($10); if (seq_len >= MIN && seq_len <= MAX) print}' | \
        samtools view -b | \
        samtools sort -@ 6 -o "${dir}/${out_file}"
}

export -f filter_bam_by_len

parallel -j 4 filter_bam_by_len {} "${bam_dir}" ::: "${bam_files[@]}"

