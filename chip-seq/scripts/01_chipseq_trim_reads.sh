#!/bin/bash
# Trim reads (Trim Galore)
# Organized from: raw/piwi_chip/scripts/processing_data/trim_reads.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=trim
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

#trim_galore --illumina --paired reads/DBCC049*_R*_001.fastq.gz
find ../data/raw_reads/ -maxdepth 1 -type f -name "*_R1_001.fastq.gz" \
    | awk -F "_R1_001.fastq.gz" '{print $1}' \
    | sort -u \
    | parallel --halt soon,fail=1 --line-buffer \
	       "trim_galore --illumina --paired -o ../data/raw_reads/ {}_R1_001.fastq.gz {}_R2_001.fastq.gz"
