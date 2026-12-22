#!/bin/bash
# Index BAMs
# Organized from: raw/piwi_chip/scripts/processing_data/bam_index_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=bam_index
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

set -euo pipefail

bam_dir=$(readlink -f "../processed/mapped")

readarray -t bam_files< <(find "$bam_dir" -maxdepth 1 -type f -name "*sorted.bam" ! -name "*.bai")

for bam in "${bam_files[@]}"
do
    samtools index "$bam"
done
