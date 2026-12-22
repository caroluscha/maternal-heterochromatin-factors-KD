#!/bin/bash
# Sort heatmap matrices
# Organized from: raw/piwi_chip/scripts/processing_data/sort_heatmap_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=sort_heatmat
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=8
#SBATCH --time=100:00:00

set -euo pipefail

source "$(conda info --base)"/etc/profile.d/conda.sh
conda activate deeptools_env

mat_dir="../processed/heatmatrix"
mkdir -p "$mat_dir"
bw_dir=$(readlink -f ../processed/enrich/1bp)
peaks_dir=$(readlink -f "../processed/peaks")
metadata_dir=$(readlink -f "../../reference/metadata")
metadata_file="piwi_metadata_chip.tsv"

peaks_groups=(
    "HP1a_emb_st5_H3K9me3" "HP1a_emb_st4_H3K9me3"
    "HP1a_emb_st4_H3"
    "piwi_emb_st5_H3K9me3" "piwi_emb_st4_H3K9me3"
    "piwi_emb_st4_H3"
    "nos_emb_st5_H3K9me3" "nos_emb_st4_H3K9me3"
    "nos_emb_st4_H3"
    "piwi_no_driver_emb_st4_H3K9me3" "piwi_no_driver_emb_st5_H3K9me3"
    "CanS_emb_st4_H3K9me3" "CanS_emb_st5_H3K9me3"
)

readarray -t enrich_groups< <(awk -F'\t' 'NR>1 {print $10}' "$metadata_dir/$metadata_file" | sort -u)

for i in "${!peaks_groups[@]}"
do
    peak_group=${peaks_groups[$i]}

    for j in "${!enrich_groups[@]}"
    do
        enrich_group=${enrich_groups[$j]}
        enrich_bw=($(find "$bw_dir" -maxdepth 1 -type f -name "${enrich_group}_1bp*.bw" -print))
        peaks_file=($(find "$peaks_dir/$peak_group" -maxdepth 1 -type f -name "${peak_group}_narrow_summits.bed" -print))
        peak_mat_dir="${mat_dir}/${peak_group}_peaks"
        mkdir -p "$peak_mat_dir"

        in_mat="${peak_mat_dir}/${peak_group}_peaks_${enrich_group}_enrich_wind1kb_bin1bp.mat.gz"
        out_mat="${peak_mat_dir}/${peak_group}_peaks_${enrich_group}_enrich_wind1kb_bin1bp.sorted.mat.gz"

         if (( ${#peaks_file[@]} != 1 )); then
            echo "ERROR: expected exactly 1 peaks file for ${peak_group}, found ${#peaks_file[@]}"
            printf '  %s\n' "${peaks_file[@]}"
            exit 1
        fi

        if [[ -s "$out_mat" ]]; then
            echo "SKIP: sorted matrix already exists → $out_mat"
            continue
        fi

        if [[ ! -s "$in_mat" ]]; then
            echo "ERROR: input matrix not found (or empty): $in_mat"
            exit 1
        fi

        echo ""
        echo "peaks summits : $peaks_file"
        echo "input  matrix : $in_mat"
        echo "output matrix : $out_mat"

        computeMatrixOperations sort \
        -m "$in_mat" \
        -R "$peaks_file" \
        -o "${out_mat}"
    done
done

echo "All Done"