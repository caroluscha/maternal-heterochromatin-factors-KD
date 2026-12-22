#!/bin/bash
# featureCounts tables to BED for enrichment
# Organized from: raw/piwi_chip/scripts/processing_data/featcount2bed_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=featcounts2bed
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

featcounts_dir=$(readlink -f "../processed/counts/featcounts")
readarray -t featcounts_files< <(find "$featcounts_dir" -maxdepth 1 -type f -name "*_mappedtodmel_transposon_sequence_set_featcounts_TEcon_chip.txt" ! -name "*.summary" -printf "%f\n")

for i in ${!featcounts_files[@]}
do
    featcounts_file=${featcounts_files[$i]}
    outfile="${featcounts_file/.txt/.bed}"

    echo ""
    echo "feature counts file: $featcounts_file"
    echo "output bed file: $outfile"
    echo "feature counts directory: $featcounts_dir"

    awk 'NR > 2 {print $1, 0, $6, $7}' OFS='\t' "$featcounts_dir/$featcounts_file" > "$featcounts_dir/$outfile"
done