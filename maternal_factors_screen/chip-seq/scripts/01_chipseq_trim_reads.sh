#!/bin/bash
# Trim reads (Trim Galore)
# Organized from: raw/piwi_chip/scripts/processing_data/trim_reads.sh
# STATUS: reviewed (Dec 29, 2026)
# Job name:
#SBATCH --job-name=trim
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

# Run from maternal_factors_screen/chip-seq/scripts/
# Input:  ../data/raw_reads/<library>_R1_001.fastq.gz, <library>_R2_001.fastq.gz
# Output: ../processed/trimmed_reads/<library>_R1_001_val_1.fq.gz, <library>_R2_001_val_2.fq.gz (read by 02)

set -euo pipefail

raw_dir="../data/raw_reads"
out_dir="../processed/trimmed_reads"
mkdir -p "$out_dir"

find "$raw_dir" -maxdepth 1 -type f -name "*_R1_001.fastq.gz" \
    | awk -F "_R1_001.fastq.gz" '{print $1}' \
    | sort -u \
    | parallel --halt soon,fail=1 --line-buffer \
	       "trim_galore --illumina --paired -o $out_dir {}_R1_001.fastq.gz {}_R2_001.fastq.gz"
