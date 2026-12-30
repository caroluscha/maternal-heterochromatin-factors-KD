#!/bin/bash
# ChIP enrichment over input at 1bp (bigWig)
# Organized from: raw/piwi_chip/scripts/processing_data/get_enrich_bw_sbatch.sh
# STATUS: reviewed (Dec 29, 2026)
#Job name:
#SBATCH --job-name=bw_enrich
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

# Output: ../processed/enrich/1bp/<chip>_mappedtodmel-all-chromosome-r6.61_1bp.enrich4.bw -> 08b
# 1. Environment Setup
source "$(conda info --base)"/etc/profile.d/conda.sh
conda activate deeptools_env

# 2. Local Node Storage Setup & Cleanup Trap
LOCAL_TMP="/tmp/${USER}_${SLURM_JOB_ID}"
mkdir -p "$LOCAL_TMP"

# This trap ensures the temp folder is deleted no matter how the script exits
trap 'echo "Cleaning up local temp dir: $LOCAL_TMP"; rm -rf "$LOCAL_TMP"' EXIT

# 3. Define Directories & Files
meta_dir=$(readlink -f "../../../reference/metadata")
metadata_file="piwi_metadata_chip_flybase.tsv"
metadata_path="$meta_dir/$metadata_file"

medcov_file="../../../reference/tables/dmel_chip_median_cov_100kb.txt"
bw_dir=$(readlink -f "../processed/genome_coverage/1bp")
enrich_dir=$(readlink -f "../processed/enrich/1bp")

mkdir -p "$enrich_dir"

# 4. Helper Function: Extract median coverage
get_medcov() {
    local file_path=$1
    local meta=$2
    local base=$(basename "$file_path")
    local id="${base%%_mappedto*}"

    awk -v id="$id" -F'\t' '
        NR==1 {
            for(i=1; i<=NF; i++) {
                if($i == "file") file_col = i;
                if($i == "median_cov") cov_col = i;
            }
        }
        NR>1 {
            file_val = $file_col
            sub(".*/", "", file_val)
            sub("_mappedto.*", "", file_val)
            if (file_val == id) {
                print $cov_col
                exit
            }
        }
    ' "$meta"
}

# 5. Main Processing Loop
readarray -t chip_basenames < <(awk -F'\t' 'NR>1 {print $1}' "$metadata_path")
readarray -t input_basenames < <(awk -F'\t' 'NR>1 {print $2}' "$metadata_path")
readarray -t genomes < <(awk -F '\t' 'NR > 1 {print $8}' "$metadata_path")

for i in ${!chip_basenames[@]}; do

    chip_name="${chip_basenames[$i]}"
    input_name="${input_basenames[$i]}"
    genome=${genomes[$i]}
    win_size="1bp"

    # Construct full BigWig paths
    chip_bw=$(find "$bw_dir" -maxdepth 1 -type f -name "${chip_name}_mappedto${genome}_${win_size}_meancov.bw" -printf "%p\n" -quit)
    input_bw=$(find "$bw_dir" -maxdepth 1 -type f -name "${input_name}_mappedto${genome}_${win_size}_meancov.bw" -printf "%p\n" -quit)

    # Stop if either bigWig is missing, so 08b never averages an incomplete set
    if [[ -z "$chip_bw" || -z "$input_bw" ]]; then
        echo "ERROR: missing ChIP or input 1bp bigWig for $chip_name (04)" >&2
        exit 1
    fi

    chip_base=$(basename "$chip_bw" _meancov.bw)
    out_bw="${enrich_dir}/${chip_base}.enrich4.bw"

    echo "----------------------------------------"
    echo "Processing Library: $chip_name"

    # Extract coverages
    medcov_chip=$(get_medcov "$chip_bw" "$medcov_file")
    medcov_input=$(get_medcov "$input_bw" "$medcov_file")

    if [[ -z "$medcov_chip" || -z "$medcov_input" ]]; then
        echo "ERROR: median coverage not found for $chip_name or its input in $medcov_file (06)" >&2
        exit 1
    fi

    echo "Median coverage ChIP ($chip_name): $medcov_chip"
    echo "Median coverage Input ($input_name): $medcov_input"

    # Calculate inverse scaling factors
    scale_chip=$(awk -v cov="$medcov_chip" 'BEGIN {print 1/cov}')
    scale_input=$(awk -v cov="$medcov_input" 'BEGIN {print 1/cov}')

    # --- STAGE IN ---
    echo "Copying inputs to local node storage ($LOCAL_TMP)..."
    cp "$chip_bw" "$input_bw" "$LOCAL_TMP/"

    local_chip="$LOCAL_TMP/$(basename "$chip_bw")"
    local_input="$LOCAL_TMP/$(basename "$input_bw")"
    local_out="$LOCAL_TMP/${chip_base}_1bp.bw"

    # --- COMPUTE ---
    echo "Running bigwigCompare on ${SLURM_CPUS_PER_TASK} cores..."

    bigwigCompare \
        -b1 "$local_chip" \
        -b2 "$local_input" \
        -o "$local_out" \
        --binSize 1 \
        --scaleFactors "${scale_chip}:${scale_input}" \
        --pseudocount 0.01 \
        --operation log2 \
        --skipZeroOverZero \
        -p "${SLURM_CPUS_PER_TASK}"

    # --- STAGE OUT ---
    echo "Copying result back to scratch..."
    cp "$local_out" "$out_bw"

    # Clear the node temp files before the next library
    rm -f "$local_chip" "$local_input" "$local_out"

    echo "Finished generating: $out_bw"
    echo "----------------------------------------"
done

echo "All libraries processed successfully."