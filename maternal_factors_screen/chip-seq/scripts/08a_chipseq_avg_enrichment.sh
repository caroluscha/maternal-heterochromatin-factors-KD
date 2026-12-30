#!/bin/bash
# Average enrichment over replicates of each condition (get_avg_enrich.R)
# Organized from: raw/piwi_chip/scripts/processing_data/get_avg_enrich_sbatch.sh
# STATUS: reviewed (Dec 29, 2026)
# Job name:
#SBATCH --job-name=avgenrich
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

# Run from <paper>/chip-seq/scripts/
# Groups replicates by the Condition column (11) of the metadata sheet, e.g. HP1a_emb_st5_H3K9me3
# Input:  ../processed/enrich/20kb/*_20kb.enrich4, ../processed/enrich/featcounts/*_featcounts_repeat_chip.enrich4 (07a)
# Output: ../processed/enrich/20kb/<condition>_20kb_avg.enrich4                     -> genome-wide figures
#         ../processed/enrich/featcounts/<condition>_featcounts_repeat_chip_avg.enrich4 -> TE heatmaps / TE tables

set -euo pipefail

get_avg_enrich=../../../helper_scripts/get_avg_enrich.R
meta_path=$(readlink -f ../../../reference/metadata/piwi_metadata_chip_flybase.tsv)
genome="dmel-all-chromosome-r6.61"

readarray -t group_ids < <(awk -F '\t' 'NR > 1 {print $11}' "$meta_path" | sort -u)

# label | enrichment suffix (after <lib>_mappedto<genome>) | output suffix
sets=("20kb|_20kb.enrich4|_20kb_avg.enrich4"
      "featcounts|_featcounts_repeat_chip.enrich4|_featcounts_repeat_chip_avg.enrich4")

for set in "${sets[@]}"; do
    IFS='|' read -r label suffix out_suffix <<< "$set"
    enrich_dir=$(readlink -f "../processed/enrich/$label")
    for group_id in "${group_ids[@]}"; do
        readarray -t chips < <(awk -F '\t' -v grp="$group_id" '$11 == grp {print $1}' "$meta_path")
        files=()
        for name in "${chips[@]}"; do
            f="$enrich_dir/${name}_mappedto${genome}${suffix}"
            [[ -f "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
            files+=("$f")
        done
        Rscript "$get_avg_enrich" --enrich "$(IFS=,; echo "${files[*]}")" --out "$enrich_dir/${group_id}${out_suffix}"
    done
done
