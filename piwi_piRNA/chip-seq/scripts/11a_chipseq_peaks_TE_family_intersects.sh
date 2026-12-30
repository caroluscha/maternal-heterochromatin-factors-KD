#!/bin/bash
# Intersect peaks with TE family annotations
# Organized from: raw/piwi_chip/scripts/processing_data/TE_family_anno_peaks_intersects_batch.sh
# STATUS: reviewed (Dec 30, 2026)
#Job name:
#SBATCH --job-name=make_anno_beds
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

bed_dir=$(readlink -f "../../../reference/annotations/feature_beds")
peaks_dir=$(readlink -f "../processed/peaks")

# FIXED: Added 'f' to readlink
TE_list_path=$(readlink -f "../../../reference/annotations/dmel_TE_list_table.txt")

meta_path=$(readlink -f ../../../reference/metadata/piwi_metadata_chip_flybase.tsv)
readarray -t peaks_genotypes < <(awk -F '\t' 'NR > 1 {print $11}' "$meta_path" | sort -u)   # every condition in the sheet
peaks_genotypes+=(control_master_emb_st4_H3K9me3 control_master_emb_st5_H3K9me3)            # control master peaks (09b; integrative 01)


readarray -t TE_fam_list < <(awk -F'\t' 'NR>1 {print $2}' "$TE_list_path" | sort -u)

### Filter peaks for features ###
peak_type="_narrow"
peak_file_suffix="_peaks.narrowPeak"

for i in "${!peaks_genotypes[@]}"; do
    geno="${peaks_genotypes[$i]}"
    peak_path="${peaks_dir}/${geno}_narrow/${geno}_TE_assc_narrow_summit.bed"
    peak_path_sorted="${peaks_dir}/${geno}_narrow/${geno}_TE_assc_narrow_summit.sorted.bed"
    sort -k1,1 -k2,2n "${peak_path}" -o "${peak_path_sorted}"

    for j in "${!TE_fam_list[@]}"; do
        TE_fam="${TE_fam_list[$j]}"

        TE_fam_anno="${bed_dir}/dmel-all-chromosome-r6.61_${TE_fam}_only.bed"
        out_TE_peaks="${peak_path%_TE_assc_narrow_summit.bed}_${TE_fam}_assc_narrow_summit.bed"
        TE_fam_anno_sorted="${bed_dir}/dmel-all-chromosome-r6.61_${TE_fam}_only.sorted.bed"

        sort -k1,1 -k2,2n "${TE_fam_anno}" -o "${TE_fam_anno_sorted}"

        # Check if the TE annotation file actually exists before running bedtools
        if [[ -f "$TE_fam_anno" ]]; then
            # Keep the closest TE of this family for every summit (distance in the last column; -1 = none on that chromosome).
            # Summits come from TE-associated peaks, so the closest TE overall is within the peak; 11b picks the closest family.
            bedtools closest -a "${peak_path_sorted}" -b "${TE_fam_anno_sorted}" -d -t first | awk '$NF >= 0' > "${out_TE_peaks}"
        else
            echo "Warning: Annotation file not found for ${TE_fam}"
        fi
    done

    echo "all peaks done for $geno"
done

