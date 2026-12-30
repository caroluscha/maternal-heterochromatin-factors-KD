#!/bin/bash
# Read length histograms
# Organized from: raw/piwi_small_RNA/scripts/processing_data/read_len_hist_sbatch.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=read_len_hist
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --ntasks=4
#SBATCH --time=100:00:00

# Run from piwi_piRNA/small-rna-seq/scripts/
# Input:  ../processed/genome_alignments/ feature-assigned and unassigned read BEDs (06), miRNA BAMs (02), 23-30 nt BAMs (04)
#         (the full genome BAM/BED and the TE-consensus files are skipped)
# Output: ../processed/read_length_distribution/<stem>_read_len_hist.txt -> Fig S15

set -euo pipefail

read_length_hist=../../../helper_scripts/read_length_hist.sh
read_dir=$(readlink -f ../processed/genome_alignments)

mkdir -p "../processed/read_length_distribution"
out_dir=$(readlink -f "../processed/read_length_distribution")

readarray -t reads_files < <(
  find "$read_dir" -maxdepth 1 -type f \
    \( -name "*.intersect.bed" -o -name "*.sorted.bed" -o -name "*.sorted.bam" -o -name "*unassigned.bed" \) \
    ! -name "*_ncRNAfiltered_mappedtodmel-all-chromosome-r6.61.sorted.*" \
    ! -name "*dmel_transposon*" \
    -printf "%f\n"
)

for i in ${!reads_files[@]}
do
    read_file=${reads_files[$i]}
    read_path="$read_dir/$read_file"

    case "$read_file" in
    *.intersect.bed) stem=${read_file%.intersect.bed} ;;
    *.sorted.bed)    stem=${read_file%.sorted.bed} ;;
    *.sorted.bam)    stem=${read_file%.sorted.bam} ;;
    *unassigned.bed) stem=${read_file%.bed} ;;   # keep "..._unassigned"
    *.bed)           stem=${read_file%.bed} ;;
    *)               stem=${read_file%.*} ;;     # generic fallback
    esac

    out_file="${stem}_read_len_hist.txt"
    out_path="$out_dir/$out_file"

    echo ""
    echo "read bed/bam: $read_path"
    echo "out path: $out_path"

    $read_length_hist -i "$read_path" -o "$out_path" -t 6
done

