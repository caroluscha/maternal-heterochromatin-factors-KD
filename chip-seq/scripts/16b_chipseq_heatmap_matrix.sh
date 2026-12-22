#!/bin/bash
# deepTools computeMatrix for peak heatmaps
# Organized from: raw/piwi_chip/scripts/processing_data/get_heatmatrix.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=heatmat
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

source "$(conda info --base)"/etc/profile.d/conda.sh
conda activate deeptools_env

mat_dir="../processed/heatmatrix"
mkdir -p "$mat_dir"
bw_dir=$(readlink -f "../processed/enrich/1bp")
peaks_dir=$(readlink -f "../processed/peaks")
metadata_dir=$(readlink -f "../../reference/metadata")
metadata_file="piwi_metadata_chip_flybase.tsv"

#
#
#
peaks_groups=(
nos_emb_st5_H3K9me3
nos_emb_st4_H3K9me3
   )

enrich_groups=(
nos_emb_st4_H3K9me3
nos_emb_st5_H3K9me3
CanS_emb_st4_H3K9me3
CanS_emb_st5_H3K9me3
)

feature_groups=(
    TE_assc
    satel_assc
    gene_assc
    intergenic_assc
)

echo "Starting..."
for i in "${!peaks_groups[@]}"
do
    peak_group=${peaks_groups[$i]}
    group_peak_dir="${peaks_dir}/${peak_group}_narrow"
    peak_mat_dir="${mat_dir}/${peak_group}_narrow_heatmat"
    mkdir -p "${mat_dir}/${peak_group}_narrow_heatmat"

    for j in "${!enrich_groups[@]}"
    do
        enrich_group=${enrich_groups[$j]}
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
    echo "heatmatrix extraction complete"
done
