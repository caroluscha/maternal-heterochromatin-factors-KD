#!/bin/bash
# Average replicate enrichment (bigWig)
# Organized from: raw/piwi_chip/scripts/processing_data/get_avg_enrich_bw_sbatch.sh
# STATUS: reviewed (Dec 29, 2026)
#Job name:
#SBATCH --job-name=avgenrich
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

source "$(conda info --base)"/etc/profile.d/conda.sh
conda activate deeptools_env

# Run from <paper>/chip-seq/scripts/
# Averages the 1bp enrichment bigWigs (07b) over replicates of each condition (column 11) with deepTools bigwigAverage
# Input:  ../processed/enrich/1bp/<chip>_mappedtodmel-all-chromosome-r6.61_1bp.enrich4.bw (07b)
# Output: ../processed/enrich/1bp/<condition>_1bp_avg.enrich4.bw -> heatmap matrices (12)

meta_path=$(readlink -f ../../../reference/metadata/piwi_metadata_chip_flybase.tsv)
enrich_dir=$(readlink -f ../processed/enrich/1bp)
suffix="_mappedtodmel-all-chromosome-r6.61_1bp.enrich4.bw"

readarray -t group_ids < <(awk -F '\t' 'NR > 1 {print $11}' "$meta_path" | sort -u)

for group_id in "${group_ids[@]}"; do
    readarray -t chips < <(awk -F '\t' -v grp="$group_id" '$11 == grp {print $1}' "$meta_path")
    files=()
    for name in "${chips[@]}"; do
        f="$enrich_dir/${name}${suffix}"
        [[ -f "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
        files+=("$f")
    done
    out="$enrich_dir/${group_id}_1bp_avg.enrich4.bw"
    echo "$group_id: ${#files[@]} replicates -> $out"
    # --binSize 1 keeps the average at 1bp (bigwigAverage defaults to 50bp bins)
    bigwigAverage -b "${files[@]}" -o "$out" --binSize 1 -p "${SLURM_CPUS_PER_TASK:-24}"
done
