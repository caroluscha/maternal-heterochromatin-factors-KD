#!/bin/bash
# Run 11a for each ChIP
# Organized from: raw/piwi_chip/scripts/processing_data/norm_enrich_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=enrich_norm
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

#usage: Rscript $norm_enrich --enrich CHIPFILE --input INPUTFILE --medcov MEDCOVFILE --enr_out BASENAME

norm_enrich=../processed/chip-seq/scripts/processing_data/norm_enrich.R
win_sizes=(1bp)

tables_dir=$(readlink -f "../../reference/tables")
#medata table full path setup
meta_dir=$(readlink -f ../../reference/metadata)
enrich_meta="all_melchip_spikein_factor.final.txt"
enrich_meta_path="$tables_dir/$enrich_meta"

#median coverage table full path setup
norm_scal_fac_file="all_melchip_spikein_factor.final.txt"
norm_scal_fac_path="$tables_dir/$norm_scal_fac_file"

#counts_dir=../processed/subcounts/mapped
#counts_dir=../processed/outbed/$win_size
#sbatch script for caluclating enrichment from chip, input, and median coverage file

#save chip ids, input ids, and genome into array
readarray -t chip_ids < <(awk -F '\t' 'NR > 1 {print $1}' "$enrich_meta_path")

for i in ${!win_sizes[@]}
do
	win_size=${win_sizes[$i]}
	echo ""
	echo "Window size: ${win_size}"
	echo ""

    for j in ${!chip_ids[@]}
    do
		chip_id=${chip_ids[$j]}

		enrich_dir=$(readlink -f "../processed/enrich/$win_size")
		### enrichment files ###
		chip=$(find "$enrich_dir" -maxdepth 1 -type f -name "${chip_id}_*.enrich4" ! -name "*norm*" ! -name "*gene*" -name "*_mappedtodmel-all-chromosome-r6.61*" -printf "%p\n" -quit)

		echo ""
		echo "enrich: "${chip}
		echo "norm scaling factor file: "${norm_scal_fac_path}

		Rscript $norm_enrich --enrich ${chip} --normtable ${norm_scal_fac_path}
  done
done

#parallel --dry-run --link Rscript $get_enrich --chip {1} --input {2} --medcov $med_cov_path --enr_out {3} ::: "${chip_files[@]}" ::: "${input_files[@]}" ::: "${basenames[@]}"
