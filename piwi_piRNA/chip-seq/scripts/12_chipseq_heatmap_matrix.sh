#!/bin/bash
# deepTools computeMatrix for peak heatmaps
# Organized from: raw/piwi_chip/scripts/processing_data/get_heatmatrix.sh
# STATUS: reviewed (Dec 30, 2026)
#Job name:
#SBATCH --job-name=heatmat
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

source "$(conda info --base)"/etc/profile.d/conda.sh
conda activate deeptools_env

# Run from piwi_piRNA/chip-seq/scripts/
# For each peak set x each enrichment condition x each feature group (covers Fig 1C-D, 2A-B, S4-S6):
# computeMatrix centered on the summits (10), +/-2.5kb, 1bp bins, rows kept in summit order
# Input:  ../processed/enrich/1bp/<condition>_1bp_avg.enrich4.bw (08b)
#         ../processed/peaks/<peaks>_narrow/<peaks>_<feature>_narrow_summit.bed (10)
# Output: ../processed/heatmatrix/<peaks>_narrow_heatmat/<peaks>_peaks_<condition>_enrich_<feature>_wind5kb_bin1bp.mat.gz

mat_dir="../processed/heatmatrix"
mkdir -p "$mat_dir"
bw_dir=$(readlink -f "../processed/enrich/1bp")
peaks_dir=$(readlink -f "../processed/peaks")

peaks_groups=(
control_master_emb_st5_H3K9me3
control_master_emb_st4_H3K9me3
piwi_emb_st4_H3K9me3
   )

enrich_groups=(
nos_emb_st4_H3K9me3
nos_emb_st5_H3K9me3
CanS_emb_st4_H3K9me3
CanS_emb_st5_H3K9me3
piwi_no_driver_emb_st4_H3K9me3
piwi_no_driver_emb_st5_H3K9me3
piwi_emb_st4_H3K9me3
piwi_emb_st5_H3K9me3
nos_emb_st4_H3
piwi_emb_st4_H3
)
# control master st5 peaks: nos/CanS/UAS-piwi/piwi st4 -> Fig 1C, st5 -> Fig 1D; nos/piwi st4 H3 -> Fig S4
# control master st4 peaks: nos/piwi st4-st5 -> Fig 2A; nos/piwi st4 H3 -> Fig S5
# piwi st4 peaks: nos/piwi st4-st5 -> Fig 2B; nos/piwi st4 H3 + piwi st4 H3K9me3 -> Fig S6

feature_groups=(
    TE_assc
    satel_assc
    gene_assc
    intergenic_assc
)

for peak_group in "${peaks_groups[@]}"; do
    group_peak_dir="${peaks_dir}/${peak_group}_narrow"
    peak_mat_dir="${mat_dir}/${peak_group}_narrow_heatmat"
    mkdir -p "$peak_mat_dir"
    for enrich_group in "${enrich_groups[@]}"; do
        enrich_bw=$(find "$bw_dir" -maxdepth 1 -type f -name "${enrich_group}_1bp_avg.enrich4.bw" -print)
        for k in "${!feature_groups[@]}"
        do
          feature="${feature_groups[$k]}"
          peaks_file=$(find "$group_peak_dir" -maxdepth 1 -type f -name "*_${feature}_narrow_summit.bed" ! -name "*_merged*" -print)
          out_mat="${peak_mat_dir}/${peak_group}_peaks_${enrich_group}_enrich_${feature}_wind5kb_bin1bp.mat.gz"

        # Check 1: Did find return zero results?
            if [[ -z "$enrich_bw" ]]; then
                echo "ERROR: 0 .bw files found for ${enrich_group}"
                exit 1
            fi

            if [[ -z "$peaks_file" ]]; then
                echo "ERROR: 0 peaks files found for ${peak_group} and feature ${feature}"
                exit 1
            fi

            # Check 2: Did find return multiple files (contains a newline)?
            if [[ "$enrich_bw" == *$'\n'* ]]; then
                echo "ERROR: Multiple .bw files found for ${enrich_group}:"
                echo "$enrich_bw"
                exit 1
            fi

            if [[ "$peaks_file" == *$'\n'* ]]; then
                echo "ERROR: Multiple peaks files found for ${peak_group} and feature ${feature}:"
                echo "$peaks_file"
                exit 1
            fi

            # Check 3: Is the summit bed file empty?
            if [[ ! -s "$peaks_file" ]]; then
                echo "[skip] summit bed file is empty: $peaks_file"
                continue
            fi

            # Safe skip check for set -e execution
            if [[ -s "$out_mat" ]]; then
                echo "[skip] exists: $out_mat"
                continue
            fi

        echo ""
        echo "enrich bw: ${enrich_bw}"
        echo "peaks summit: ${peaks_file}"
        echo "output matrix: $out_mat"

        computeMatrix reference-point \
        -S "$enrich_bw" \
        -R "$peaks_file" \
        --referencePoint center \
        -b 2500 -a 2500 \
        --binSize 1 \
        --missingDataAsZero \
        --sortRegions keep \
        --numberOfProcessors 24 \
        -o "${out_mat}"
        done
    done
done
echo "heatmatrix extraction complete"
