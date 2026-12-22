#!/bin/bash
# Median coverage from 1kb windows collapsed to 20kb
# Organized from: raw/piwi_chip/scripts/processing_data/get_med_cov_1kb_20kb.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=med_cov_1kb_20kb
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=12
#SBATCH --time=72:00:00

#script for getting median coverages
set -euo pipefail

med_cov=../../scripts/helper_scripts/get_med_cov_1kbto20kb.R

cov_dir=$(readlink -f ../processed/outbed/1kb)
out_dir=$(readlink -f ../../reference/tables)
mkdir -p "$out_dir"

files=$(find "$cov_dir" -maxdepth 1 -type f -name "*dmel*_1kb_sorted_meancov.bed" -printf "%p," | sed 's/,$//')
#chr=(Muller_B,Muller_DC,Muller_E,Muller_F)
#chr=(Muller_B,Muller_E,Muller_F)
#chr=(MullerB,MullerE,MullerF)
chr="2L,2R,3L,3R,4"
xchr="X"
#chr=(NC_007417.3,NC_007418.3,NC_007419.2,NC_007420.3,NC_007421.3,NC_007422.5,NC_007423.3,NC_007424.3,NC_007425.3)
out_file="${out_dir}/dmel_chip_median_cov_1kbto20kb.txt"

echo "$files"
echo "$chr"
echo "$out_file"

Rscript "$med_cov" --files "$files" --chr "$chr" --xchr "$xchr" --out "$out_file"