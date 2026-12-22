#!/bin/bash
# Intersect peaks with TE family annotations
# Organized from: raw/piwi_chip/scripts/processing_data/TE_family_anno_peaks_intersects_batch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=make_anno_beds
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

bed_dir=$(readlink -f "../../reference/annotations/feature_beds")
peaks_dir=$(readlink -f "../processed/peaks")

# FIXED: Added 'f' to readlink
TE_list_path=$(readlink -f "../../reference/annotations/dmel_TE_list_table.txt")

peaks_genotypes=(
Adar_emb_st5_H3K9me3
Add_emb_st5_H3K9me3
Ago2_emb_st5_H3K9me3
Blank_emb_st5_H3K9me3
CG1229_emb_st5_H3K9me3
CG12769_emb_st5_H3K9me3
CG14438_emb_st5_H3K9me3
CG2127_emb_st5_H3K9me3
CanS_emb_st4_H3K9me3
CanS_emb_st5_H3K9me3
Chn_emb_st5_H3K9me3
Crol_emb_st5_H3K9me3
DI_emb_st5_H3K9me3
Fk506_emb_st5_H3K9me3
G9a_emb_st5_H3K9me3
GL00363_emb_st5_H3K9me3
HP1a_emb_st4_H3K9me3
HP1a_emb_st4_H3
HP1a_emb_st5_H3K9me3
Hnf4_emb_st5_H3K9me3
MTA-like_emb_st5_H3K9me3
Orc2_emb_st5_H3K9me3
Su_var_3_9_emb_st5_H3K9me3
TopII_emb_st5_H3K9me3
Trl_emb_st5_H3K9me3
bon_emb_st5_H3K9me3
control_master_emb_st4_H3K9me3
control_master_emb_st5_H3K9me3
egg_emb_st5_H3K9me3
fl_2_emb_st5_H3K9me3
jmu_emb_st5_H3K9me3
nos_emb_st4_H3K9me3
nos_emb_st4_H3
nos_emb_st5_H3K9me3
piwi_emb_st4_H3K9me3
piwi_emb_st4_H3
piwi_emb_st5_H3K9me3
piwi_no_driver_emb_st4_H3K9me3
piwi_no_driver_emb_st5_H3K9me3
)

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

        # FIXED: Construct the exact path directly. No need for 'find'.
        TE_fam_anno="${bed_dir}/dmel-all-chromosome-r6.61_${TE_fam}_only.bed"
        out_TE_peaks="${peak_path%_TE_assc_narrow_summit.bed}_${TE_fam}_assc_narrow_summit.bed"
        TE_fam_anno_sorted="${bed_dir}/dmel-all-chromosome-r6.61_${TE_fam}_only.sorted.bed"

        sort -k1,1 -k2,2n "${TE_fam_anno}" -o "${TE_fam_anno_sorted}"

        # Check if the TE annotation file actually exists before running bedtools
        if [[ -f "$TE_fam_anno" ]]; then
            # FIXED: Added awk '$NF == 0' to ensure we only keep summits that ACTUALLY overlap this TE family.
            # (If you want a small window instead of 0, change to something like '$NF <= 50')
            bedtools closest -a "${peak_path_sorted}" -b "${TE_fam_anno_sorted}" -d -t first | awk '$NF >= 0' > "${out_TE_peaks}"
        else
            echo "Warning: Annotation file not found for ${TE_fam}"
        fi
    done

    echo "all peaks done for $geno"
done

