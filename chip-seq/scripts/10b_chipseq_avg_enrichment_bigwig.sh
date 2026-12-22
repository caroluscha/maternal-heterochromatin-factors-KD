#!/bin/bash
# Average replicate enrichment (bigWig)
# Organized from: raw/piwi_chip/scripts/processing_data/get_avg_enrich_bw_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=avgenrich
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

source "$(conda info --base)"/etc/profile.d/conda.sh
conda activate deeptools_env

#script to make an average enrichment file from replicate chip enrichment files
#enrich files need to comma seperated (EX. ENRICH1,ENRICH2,ENRICH3)
#output file will have a "_avg.enrich" at the ending
#USAGE: Rscript $get_avg_enrich --enrich ENRICH1,ENRICH2,ENRICH3 --out OUTPUT
get_avg_enrich=../../scripts/helper_scripts/get_avg_enrich.R

meta_dir=$(readlink -f "../../reference/metadata")
#metadata_file="piwi_metadata_chip.tsv"
metadata_file="piwi_metadata_chip_flybase.tsv"
metadata_path="$meta_dir/$metadata_file"

window_sizes=(1bp)

readarray -t group_ids < <(awk -F'\t' 'NR>1 {print $11}' "$metadata_path" | sort -u)

for j in ${!window_sizes[@]}
do
	window_size=${window_sizes[$j]}
	enrich_dir=$(readlink -f "../processed/enrich/${window_size}")

	for i in ${!group_ids[@]}
	do
    	group_id=${group_ids[$i]}
		echo "---------------------------------------------"
		echo "Staring avg enrichment for ${group_id}"
		echo ""
		#Get all chip files and put commas in between for script input
		chip_files=()
    	readarray -t chips_basenames< <(awk -F'\t' -v grp="$group_id" '$11 == grp {print $1}' "$metadata_path")

		#for genomic windows
		enrich_suffix="_mappedtodmel-all-chromosome-r6.61_${window_size}.enrich4.bw"

    	for name in ${chips_basenames[@]}
    	do

			filepath=$(find "$enrich_dir" -maxdepth 1 -type f -name "${name}${enrich_suffix}" -print)
			echo ""
			echo "Library name: $name"
			echo "enrichment file: $filepath"
			echo "group: $group_id"
        	chip_files+=($filepath)
    	done

		#for genomic enrichment
		out="${enrich_dir}/${group_id}_${window_size}_avg.enrich4.bw"

		echo ""
		echo "enrich directory: $enrich_dir"
		echo "enrich files: ${chip_files[@]}"
		echo "output file: $out"

		#bigwigAverage -b "${chip_files[@]}" -o "$out" -p 24

		echo ""
		echo "Finished avg enrichment for ${group_id}"
		echo "---------------------------------------------"
	done

done
