#!/bin/bash
# ChIP enrichment over input, log2((ChIP/median ChIP) / (input/median input)) (get_enrich.R)
# Each library is divided by its autosomal median coverage (100kb windows, from 06), for the windows and the TE families alike
# Organized from: raw/piwi_chip/scripts/processing_data/get_enrich_sbatch.sh
# STATUS: reviewed (Dec 29, 2026)
# Job name:
#SBATCH --job-name=enrich
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

# Run from <paper>/chip-seq/scripts/
# Input:  20kb windows:   ../processed/genome_coverage/20kb/<lib>_mappedtodmel-all-chromosome-r6.61_20kb_sorted_meancov.bed (04)
#         10kb windows:   ../processed/genome_coverage/10kb/<lib>_mappedtodmel-all-chromosome-r6.61_10kb_sorted_meancov.bed (04)
#         TE families:    ../processed/featcounts/<lib>_mappedtodmel-all-chromosome-r6.61_featcounts_repeat_chip.bed (05b)
#         median coverage ../../../reference/tables/dmel_chip_median_cov_100kb.txt (06)
# Output: ../processed/enrich/20kb/<chip>_mappedtodmel-all-chromosome-r6.61_20kb.enrich4
#         ../processed/enrich/10kb/<chip>_mappedtodmel-all-chromosome-r6.61_10kb.enrich4 -> Fig S1-S2 (per library)
#         ../processed/enrich/featcounts/<chip>_mappedtodmel-all-chromosome-r6.61_featcounts_repeat_chip.enrich4

set -euo pipefail

get_enrich=../../../helper_scripts/get_enrich.R
meta_path=$(readlink -f ../../../reference/metadata/piwi_metadata_chip_flybase.tsv)
med_cov_path=$(readlink -f ../../../reference/tables/dmel_chip_median_cov_100kb.txt)
genome="dmel-all-chromosome-r6.61"

readarray -t chip_ids  < <(awk -F '\t' 'NR > 1 {print $1}' "$meta_path")
readarray -t input_ids < <(awk -F '\t' 'NR > 1 {print $2}' "$meta_path")

# label | input folder | input file suffix (after <lib>_mappedto<genome>)
sets=("20kb|../processed/genome_coverage/20kb|_20kb_sorted_meancov.bed"
      "10kb|../processed/genome_coverage/10kb|_10kb_sorted_meancov.bed"
      "featcounts|../processed/featcounts|_featcounts_repeat_chip.bed")

for set in "${sets[@]}"; do
    IFS='|' read -r label in_dir suffix <<< "$set"
    in_dir=$(readlink -f "$in_dir")
    out_dir="../processed/enrich/$label"
    mkdir -p "$out_dir"
    out_dir=$(readlink -f "$out_dir")
    for j in "${!chip_ids[@]}"; do
        chip="$in_dir/${chip_ids[$j]}_mappedto${genome}${suffix}"
        input="$in_dir/${input_ids[$j]}_mappedto${genome}${suffix}"
        [[ -f "$chip" && -f "$input" ]] || { echo "ERROR: missing $chip or $input" >&2; exit 1; }
        out_file="$out_dir/${chip_ids[$j]}_mappedto${genome}${suffix%_sorted_meancov.bed}"
        out_file="${out_file%.bed}.enrich4"
        Rscript "$get_enrich" --chip "$chip" --input "$input" --medcov "$med_cov_path" --enr_out "$out_file"
    done
done
