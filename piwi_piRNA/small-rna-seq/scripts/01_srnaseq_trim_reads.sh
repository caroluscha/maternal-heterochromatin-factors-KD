#!/bin/bash
# Trim small RNA reads (Trim Galore, single end; small RNA adapter auto-detected)
# Organized from: raw/piwi_small_RNA/scripts/processing_data/trim_reads.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=trim
#SBATCH --ntasks=24
#SBATCH --time=100:00:00
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account

# Run from piwi_piRNA/small-rna-seq/scripts/
# Input:  ../data/raw_reads/<library>_R1_001.fastq.gz
# Output: ../processed/trimmed_reads/<library>_R1_001_trimmed.fq.gz (read by 02)

set -euo pipefail

raw_dir="../data/raw_reads"
out_dir="../processed/trimmed_reads"
mkdir -p "$out_dir"

find "$raw_dir" -maxdepth 1 -type f -name "*_R1_001.fastq.gz" \
    | sort -u \
    | parallel --halt soon,fail=1 --line-buffer "trim_galore -o $out_dir {}"
