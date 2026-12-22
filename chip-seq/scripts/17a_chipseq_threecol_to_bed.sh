#!/bin/bash
# Utility: 3-column files to BED
# Organized from: raw/piwi_chip/scripts/processing_data/threecol2bed.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=3col2bed
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

set -euo pipefail

threecol_dir=$(readlink -f "../processed/counts/1bp")   # NOTE: originally a collaborator's HPC folder
bed_dir=$(readlink -f "../processed/enrich/1bp")
metadata_dir=$(readlink -f "../../reference/metadata")

metadata_file="piwi_metadata_chip_filtered.tsv"
metadata_path="$metadata_dir/$metadata_file"

readarray -t threecol_enrich < <(awk -F'\t' 'NR>1 {print $1}' "$metadata_path" | sort -u)

for i in ${!threecol_enrich[@]}
do
    lib_name=${threecol_enrich[$i]}
    threecol_path=$(find "$threecol_dir" -maxdepth 1 -type f -name "${lib_name}.1bp.norm.enrich" -print)

    if [[ -z "$threecol_path" ]]; then
        echo ""
        echo "Library ID: $lib_name"
        echo "WARNING: missing file: ${threecol_dir}/${lib_name}.1bp.norm.enrich (skipping)"
        continue
    fi

    outbed_file=${lib_name}_mappedtodmel-all-chromosome-r6.61_1bp_norm.enrich

    echo ""
    echo "Library ID: $lib_name"
    echo "3-column path: $threecol_path"
    echo "output bed path: ${bed_dir}/${outbed_file}"

    awk -F'\t' -v OFS='\t' '{print $1, $2, $2+1, $3}' "$threecol_path" > "${bed_dir}/${outbed_file}"
done
