#!/bin/bash
# Median autosomal coverage per library
# Organized from: raw/piwi_chip/scripts/processing_data/get_med_cov_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=med_cov
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=72:00:00

#script for getting median coverages

med_cov=../../scripts/helper_scripts/get_med_cov.R
wind_size="100kb"
cov_dir=$(readlink -f "../processed/counts/${wind_size}")
out_dir=$(readlink -f ../../reference/tables)
mkdir -p "$out_dir"

files=$(find "$cov_dir" -maxdepth 1 -type f -name "*dmel*_${wind_size}_sorted_meancov.bed" -printf "%p," | sed 's/,$//')
#chr=(Muller_B,Muller_DC,Muller_E,Muller_F) #for dnas and others nas species

#chr="Muller_B,Muller_E,Muller_F" #for dalb
#xchr="Muller_DC,Muller_A" #for dalb

#chr="MullerB,MullerE,MullerF" #for dmir
#xchr="MullerAD,MullerC" #for dmir

chr="2L,2R,3L,3R,4" #for dmel
xchr="X"

#chr=(NC_007417.3,NC_007418.3,NC_007419.2,NC_007420.3,NC_007421.3,NC_007422.5,NC_007423.3,NC_007424.3,NC_007425.3) #for tcas

out_file="${out_dir}/dmir_chip_median_cov_${wind_size}.txt"

echo ""
echo "$files"
echo "$chr"
echo "$out_file"

Rscript "$med_cov" --files "$files" --chr "$chr" --xchr "$xchr" --out "$out_file"