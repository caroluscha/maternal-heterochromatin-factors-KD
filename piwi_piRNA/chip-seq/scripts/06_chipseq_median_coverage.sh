#!/bin/bash
# Median coverage of 100kb windows per library, autosomes and X separately (get_med_cov.R)
# Organized from: raw/piwi_chip/scripts/processing_data/get_med_cov_sbatch.sh
# STATUS: reviewed (Dec 29, 2026)
# Job name:
#SBATCH --job-name=med_cov
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=72:00:00

# Run from piwi_piRNA/chip-seq/scripts/
# Input:  ../processed/genome_coverage/100kb/<lib>_mappedtodmel-all-chromosome-r6.61_100kb_sorted_meancov.bed (04)
# Output: ../../../reference/tables/dmel_chip_median_cov_100kb.txt  (D. mel; scales enrichment in 07a/07b)

set -euo pipefail

med_cov=../../../helper_scripts/get_med_cov.R
cov_dir=$(readlink -f "../processed/genome_coverage/100kb")
out_dir=$(readlink -f ../../../reference/tables)
mkdir -p "$out_dir"

# run_med_cov GENOME AUTOSOMES X OUTFILE
run_med_cov () {
    local files
    files=$(find "$cov_dir" -maxdepth 1 -type f -name "*_mappedto${1}_100kb_sorted_meancov.bed" -printf "%p," | sed 's/,$//')
    [[ -n "$files" ]] || { echo "ERROR: no 100kb coverage files for $1" >&2; exit 1; }
    Rscript "$med_cov" --files "$files" --chr "$2" --xchr "$3" --out "$4"
}

# D. melanogaster
run_med_cov "dmel-all-chromosome-r6.61" "2L,2R,3L,3R,4" "X" "$out_dir/dmel_chip_median_cov_100kb.txt"
