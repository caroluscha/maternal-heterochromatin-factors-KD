#!/bin/bash
# Overlap of peak sets
# Organized from: raw/piwi_chip/scripts/processing_data/peaks_overlap_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=peaks_overlap
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

peaks_dir=$(readlink -f "../processed/peaks")
overlap_dir=${peaks_dir}/peaks_overlap

mkdir -p "${overlap_dir}"

compare_peak1=(
    control_master_emb_st4_H3K9me3
    control_master_emb_st4_H3K9me3
    control_master_emb_st4_H3K9me3
    control_master_emb_st4_H3K9me3
    )

compare_peak2=(
    HP1a_emb_st5_H3K9me3
    Add_emb_st5_H3K9me3
    bon_emb_st5_H3K9me3
    CG14438_emb_st5_H3K9me3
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

