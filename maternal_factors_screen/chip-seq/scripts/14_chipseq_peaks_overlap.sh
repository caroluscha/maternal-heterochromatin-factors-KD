#!/bin/bash
# Overlap of peak sets: knockdown st5 narrow peaks that overlap nos-Gal4 st5 narrow peaks (bedtools intersect -u)
# Organized from: raw/piwi_chip/scripts/processing_data/peaks_overlap_sbatch.sh
# STATUS: reviewed (Dec 30, 2026)
#Job name:
#SBATCH --job-name=peaks_overlap
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

# Run from maternal_factors_screen/chip-seq/scripts/
# Input:  ../processed/peaks/<condition>_narrow/<condition>_narrow_peaks.narrowPeak (10)
# Output: ../processed/peaks/peaks_overlap/<KD>_emb_st5_H3K9me3_nos_emb_st5_H3K9me3_overlap_narrow_peaks.narrowPeak -> Fig S6

set -euo pipefail

peaks_dir=$(readlink -f "../processed/peaks")
overlap_dir=${peaks_dir}/peaks_overlap

mkdir -p "${overlap_dir}"

compare_peak1=(
    HP1a_emb_st5_H3K9me3
    Add_emb_st5_H3K9me3
    bon_emb_st5_H3K9me3
    CG14438_emb_st5_H3K9me3
    )

compare_peak2=(
    nos_emb_st5_H3K9me3
    nos_emb_st5_H3K9me3
    nos_emb_st5_H3K9me3
    nos_emb_st5_H3K9me3
    )

for i in ${!compare_peak1[@]}
do
    geno1=${compare_peak1[$i]}
    peak1="${peaks_dir}/${geno1}_narrow/${geno1}_narrow_peaks.narrowPeak"

    geno2=${compare_peak2[$i]}
    peak2="${peaks_dir}/${geno2}_narrow/${geno2}_narrow_peaks.narrowPeak"

    overlap_peak_path="${overlap_dir}/${geno1}_${geno2}_overlap_narrow_peaks.narrowPeak"

    echo "Comparing ${geno1} to ${geno2}..."

    bedtools intersect -a "${peak1}" -b "${peak2}" -u > "${overlap_peak_path}"

done

echo "All overlaps completed!"

