#!/bin/bash
# Turn repeat featureCounts tables into BED-like files (TE family, 0, length, count) for the enrichment step
# Organized from: raw/piwi_chip/scripts/processing_data/featcount2bed_sbatch.sh
# STATUS: reviewed (Dec 29, 2026)
# Job name:
#SBATCH --job-name=featcounts2bed
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

# Run from <paper>/chip-seq/scripts/
# Input:  ../processed/featcounts/<lib>_mappedtodmel-all-chromosome-r6.61_featcounts_repeat_chip.txt (05a)
# Output: ../processed/featcounts/<lib>_mappedtodmel-all-chromosome-r6.61_featcounts_repeat_chip.bed -> 07a (TE enrichment)

set -euo pipefail

featcounts_dir=$(readlink -f "../processed/featcounts")

find "$featcounts_dir" -maxdepth 1 -type f -name "*_featcounts_repeat_chip.txt" | while read -r featcounts_file
do
    outfile="${featcounts_file%.txt}.bed"
    # skip the featureCounts command line and header; Geneid, 0, Length, read count
    awk 'NR > 2 {print $1, 0, $6, $7}' OFS='\t' "$featcounts_file" > "$outfile"
    echo "$featcounts_file -> $outfile"
done
