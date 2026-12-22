#!/bin/bash
# Call narrow and broad peaks per group (MACS3)
# Organized from: raw/piwi_chip/scripts/processing_data/callpeaks_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=callpeaks
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

source "$(conda info --base)"/etc/profile.d/conda.sh

conda activate macs3_env

bam_dir=$(readlink -f "../processed/mapped")
meta_dir=$(readlink -f "../../reference/metadata")

#metadata_file="piwi_metadata_chip.tsv"
metadata_file="piwi_metadata_chip_flybase.tsv"

bam_suffix="_mappedtodmel-all-chromosome-r6.61.sorted.bam"
readarray -t peaks_groups< <(awk -F'\t' 'NR>1 {print $11}' "$meta_dir/$metadata_file" | sort -u)

#readarray -t peaks_groups< <(awk -F'\t' 'NR>1 {print $10}' "$meta_dir/$metadata_file" | sort -u | grep "piwi")
#peaks_groups=("piwi")
readarray -t bam_files< <(find "$bam_dir" -maxdepth 1 -type f -name "*$bam_suffix" -print)

for i in "${!peaks_groups[@]}"
do
    peak_group=${peaks_groups[$i]}

    out_dir="../processed/peaks/$peak_group"
    #mkdir -p "../processed/peaks/$peak_group"
    #group_name="piwi_st4_st5"
    group_name="${peaks_groups[$i]}"
    #peak_dir="../processed/peaks/$group_name"

    #get all chips file paths
    chip_files=()
    #for replicate level
    #readarray -t chips_basenames< <(awk -F'\t' -v grp="$peak_group" '$10 == grp {print $1}' "$meta_dir/$metadata_file")

    #for RNAi_group/antibody level
    readarray -t chips_basenames< <(awk -F'\t' -v grp="$peak_group" '$11 == grp {print $1}' "$meta_dir/$metadata_file")

    #for batch level
    #readarray -t chips_basenames< <(awk -F'\t' -v grp1="$peak_group" -v grp2="H3K9me3" '$3 == grp1 && $5 == grp2 {print $1}' "$meta_dir/$metadata_file")
    for name in ${chips_basenames[@]}
    do
        filepath=$(find "$bam_dir" -maxdepth 1 -type f -name "${name}${bam_suffix}" -print)
        chip_files+=($filepath)
    done

    #get all input file paths
    input_files=()
    #for replicate level
    #readarray -t input_basenames< <(awk -F'\t' -v grp="$peak_group" '$10 == grp {print $2}' "$meta_dir/$metadata_file")

    #for RNAi_group/antibody level
    readarray -t input_basenames< <(awk -F'\t' -v grp="$peak_group" '$11 == grp {print $2}' "$meta_dir/$metadata_file")

    #for batch level
    #readarray -t input_basenames< <(awk -F'\t' -v grp1="$peak_group" -v grp2="H3K9me3" '$3 == grp1 && $5 == grp2 {print $2}' "$meta_dir/$metadata_file")
    for name in ${input_basenames[@]}
    do
        filepath=$(find "$bam_dir" -maxdepth 1 -type f -name "${name}${bam_suffix}" -print)
        input_files+=($filepath)
    done

    echo ""
    echo -e "group:  $group_name"
    echo -e "chips: ${chip_files[@]}"
    echo -e "inputs: ${input_files[@]}"
    echo -e "output dir: ${out_dir}"

    macs3 callpeak --format BAMPE -g 1.3e8 --outdir "${out_dir}_narrow" -n "${group_name}_narrow" -t ${chip_files[@]} -c ${input_files[@]} --call-summits --qvalue 0.05
    macs3 callpeak --format BAMPE -g 1.3e8 --outdir "${out_dir}_broad" -n "${group_name}_broad" -t ${chip_files[@]} -c ${input_files[@]} --broad --qvalue 0.05 --broad-cutoff 0.1

done

