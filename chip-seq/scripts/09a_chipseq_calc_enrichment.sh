#!/bin/bash
# ChIP enrichment over input per window (get_enrich.R)
# Organized from: raw/piwi_chip/scripts/processing_data/get_enrich_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=enrich
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

#usage: Rscript $get_enrich --chip CHIPFILE --input INPUTFILE --medcov MEDCOVFILE --enr_out BASENAME

get_enrich=../../scripts/helper_scripts/get_enrich.R
win_sizes=(10kb)
mkdir -p ../processed/enrich

#medata table full path setup
meta_dir=$(readlink -f ../../reference/metadata)
chip_meta=piwi_metadata_chip_flybase.tsv
chip_meta_path="$meta_dir/$chip_meta"

#median coverage table full path setup
tables_dir=$(readlink -f "../../reference/tables")
med_cov_file="all_spike_median_cov_100kb.txt"
#med_cov_file="dmel_chip_median_cov_100kb.txt"
med_cov_path="$tables_dir/$med_cov_file"

#counts_dir=../processed/subcounts/mapped
#counts_dir=../processed/outbed/$win_size
#sbatch script for caluclating enrichment from chip, input, and median coverage file

#save chip ids, input ids, and genome into array
readarray -t chip_ids < <(awk -F '\t' 'NR > 1 {print $1}' "$chip_meta_path")
readarray -t input_ids < <(awk -F '\t' 'NR > 1 {print $2}' "$chip_meta_path")
#readarray -t genomes < <(awk -F '\t' 'NR > 1 {print $8}' "$chip_meta_path") #for chip samples
readarray -t genomes < <(awk -F '\t' 'NR > 1 {print $9}' "$chip_meta_path") #for spike-in samples

for i in ${!win_sizes[@]}
do
	win_size=${win_sizes[$i]}
	mkdir -p "../processed/enrich/$win_size"
    for j in ${!chip_ids[@]}
    do
		chip_id=${chip_ids[$j]}
		input_id=${input_ids[$j]}
		genome=${genomes[$j]}
		counts_dir=$(readlink -f "../processed/counts/$win_size")
		enrich_dir=$(readlink -f "../processed/enrich/$win_size")

		### genomic counts ###
		#chip=$(find "$counts_dir" -maxdepth 1 -type f -name "${chip_id}_mappedto${genome}_${win_size}_sorted_counts\.bed" -printf "%p\n" -quit)
		#input=$(find "$counts_dir" -maxdepth 1 -type f -name "${input_id}_mappedto${genome}_${win_size}_sorted_counts\.bed" -printf "%p\n" -quit)
		#out_file="$(readlink -f "$enrich_dir")/$(basename "$chip" | sed 's/_sorted_counts.bed$/.enrich4/')"

		### genomic avg coverage ###
		chip=$(find "$counts_dir" -maxdepth 1 -type f -name "${chip_id}_mappedto${genome}_${win_size}_sorted_meancov\.bed" -printf "%p\n" -quit)
		input=$(find "$counts_dir" -maxdepth 1 -type f -name "${input_id}_mappedto${genome}_${win_size}_sorted_meancov\.bed" -printf "%p\n" -quit)
		out_file="$(readlink -f "$enrich_dir")/$(basename "$chip" | sed 's/_sorted_meancov.bed$/.enrich4/')"

		### feature counts bed ###
		#chip=$(find "$counts_dir" -maxdepth 1 -type f -name "${chip_id}_mappedtodmel_transposon_sequence_set_featcounts_TEcon_chip.bed" -printf "%p\n" -quit)
		#input=$(find "$counts_dir" -maxdepth 1 -type f -name "${input_id}_mappedtodmel_transposon_sequence_set_featcounts_TEcon_chip.bed" -printf "%p\n" -quit)
		#out_file="$(readlink -f "$enrich_dir")/$(basename "$chip" | sed 's/.bed$/.enrich4/')"

		echo ""
		echo "chip: "${chip}
		echo "input: "${input}
		echo "median cov file: "${med_cov_path}
		echo "output: "${out_file}

		Rscript $get_enrich --chip ${chip} --input ${input} --medcov ${med_cov_path} --enr_out ${out_file}
  done
done

#parallel --dry-run --link Rscript $get_enrich --chip {1} --input {2} --medcov $med_cov_path --enr_out {3} ::: "${chip_files[@]}" ::: "${input_files[@]}" ::: "${basenames[@]}"
