#!/bin/bash
# Peak summits to BED
# Organized from: raw/piwi_chip/scripts/processing_data/narrowPeak2summitbed_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=narwpeak2summit
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

peaks_dir=$(readlink -f "../processed/peaks")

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

feature_groups=(
    TE_assc
    satel_assc
    gene_assc
    intergenic_assc
)

for i in ${!peaks_genotypes[@]}
do
    geno=${peaks_genotypes[$i]}
    geno_peak_dir="${peaks_dir}/${geno}_narrow"

    readarray -t peak_files< <(find "$geno_peak_dir" -maxdepth 1 -type f -name "*_peaks.narrowPeak" -print)
    for j in ${!feature_groups[@]}
    do
        feature=${feature_groups[$j]}
        peak_file=$(find "$geno_peak_dir" -maxdepth 1 -type f -name "*_${feature}_narrow_peaks.narrowPeak" ! -name "*merged*" -print)
        out_summit=${peak_file/_peaks.narrowPeak/_summit.bed}

        echo ""
        echo "${peak_file}"
        echo "${out_summit}"
        awk -F'\t' 'BEGIN {OFS="\t"; OFMT="%.0f"} {summit=int($2+$10); print $1, summit, summit+1, $4, $5, $6}' "${peak_file}" > "${out_summit}"
    done
done