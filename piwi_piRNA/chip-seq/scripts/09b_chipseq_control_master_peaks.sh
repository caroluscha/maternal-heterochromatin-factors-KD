#!/bin/bash
# Master control peak set from nos, CanS and piwi no-driver controls
# Organized from: raw/piwi_chip/scripts/processing_data/control_peaks_sbatch.sh
# STATUS: reviewed (Dec 30, 2026)
#Job name:
#SBATCH --job-name=peak_master_list
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

# Run from piwi_piRNA/chip-seq/scripts/
# Input:  ../processed/peaks/<control>_emb_<stage>_H3K9me3_narrow/<control>_emb_<stage>_H3K9me3_narrow_peaks.narrowPeak (09a; nos, CanS, piwi_no_driver)
# Output: ../processed/peaks/control_master_emb_<stage>_H3K9me3_narrow/control_master_emb_<stage>_H3K9me3_narrow_peaks.narrowPeak -> Fig 1C-D

peaks_dir=$(readlink -f "../processed/peaks")

stages=(st4 st5)

for i in ${!stages[@]}
do
    stage=${stages[$i]}
    ctrl_dir="${peaks_dir}/control_master_emb_${stage}_H3K9me3_narrow"
    mkdir -p "$ctrl_dir"

    echo "control folder created: $ctrl_dir"

    nos_peak_path="${peaks_dir}/nos_emb_${stage}_H3K9me3_narrow/nos_emb_${stage}_H3K9me3_narrow_peaks.narrowPeak"
    CanS_peak_path="${peaks_dir}/CanS_emb_${stage}_H3K9me3_narrow/CanS_emb_${stage}_H3K9me3_narrow_peaks.narrowPeak"
    piwi_no_driver_peak_path="${peaks_dir}/piwi_no_driver_emb_${stage}_H3K9me3_narrow/piwi_no_driver_emb_${stage}_H3K9me3_narrow_peaks.narrowPeak"

    master_control_peak_path="${ctrl_dir}/control_master_emb_${stage}_H3K9me3_narrow_peaks.narrowPeak"

    tmp_dir=$(mktemp -d)
    trap 'rm -rf "$tmp_dir"' EXIT

    # 1. Get all nos peaks that intersect with either CanS or piwi no driver
    nos_valid="${tmp_dir}/nos_valid.narrowPeak"
    bedtools intersect -a "${nos_peak_path}" -b "${CanS_peak_path}" "${piwi_no_driver_peak_path}" -u > "$nos_valid"

    echo "nos peaks validated by CanS or piwi extracted"

    # 2. Get piwi peaks that intersect with CanS (validation for remaining peaks)
    piwi_nodrive_cans_intersect="${tmp_dir}/piwi_cans_intersect.narrowPeak"
    bedtools intersect -a "${piwi_no_driver_peak_path}" -b "${CanS_peak_path}" -u > "$piwi_nodrive_cans_intersect"

    # 3. Inverse intersect (-v) to remove any of those piwi/CanS peaks already covered by our nos_valid list
    piwi_cans_unique="${tmp_dir}/piwi_cans_unique.narrowPeak"
    bedtools intersect -a "$piwi_nodrive_cans_intersect" -b "$nos_valid" -v > "$piwi_cans_unique"

    echo "remaining piwi/CanS validated peaks extracted (redundancies removed)"

    # 4. Merge the two sets and sort into the final master control list
    cat "$nos_valid" "$piwi_cans_unique" | bedtools sort -i - > "${master_control_peak_path}"

    echo "master control peaks created"
    echo "DONE for ${stage}!"

    # Clean up temp files for this loop iteration
    rm -rf "$tmp_dir"
done

