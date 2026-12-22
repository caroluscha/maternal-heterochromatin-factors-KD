#!/bin/bash
# Convert enrichment bedGraphs to bigWig
# Organized from: raw/piwi_chip/scripts/processing_data/bed2bw_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=bed2bw
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

set -euo pipefail

geno_fai=../../reference/genomes/dmel-all-chromosome-r6.61.fasta.fai
enrich_dir=$(readlink -f "../processed/enrich/1bp")

readarray -t files< <(find "$enrich_dir" -maxdepth 1 -type f -name "*avg.enrich" -print)
bedGraphToBigWig=bedGraphToBigWig

for i in ${!files[@]}
do
    file="${files[$i]}"
    sort_file="${file%.enrich}.sorted.enrich"
    outfile="${sort_file}.bw"
    echo ""
    echo $file
    echo $sort_file
    echo $outfile
    LC_ALL=C sort -k1,1 -k2,2n -o "$sort_file" "$file"
    "$bedGraphToBigWig" "$sort_file" "$geno_fai" "${outfile}"
done

# process_one() {
#   local file="$1"
#   local sort_file="${file%.enrich}.sorted.enrich"
#   local outfile="${sort_file}.bw"

#   echo "in : $file"
#   echo "tmp: $sort_file"
#   echo "out: $outfile"

#   # if your .enrich is already 4-col bedGraph, these two lines are enough:
#   LC_ALL=C sort -k1,1 -k2,2n -o "$sort_file" "$file"
#   "$bedGraphToBigWig" "$sort_file" "$geno_fai" "$outfile"
# }

# export -f process_one
# export geno_fai bedGraphToBigWig

# parallel -j "$SLURM_CPUS_PER_TASK" process_one ::: "${files[@]}"
