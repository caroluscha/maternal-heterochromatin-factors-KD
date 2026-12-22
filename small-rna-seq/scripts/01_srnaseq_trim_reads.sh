#!/bin/bash
# Trim small RNA reads
# Organized from: raw/piwi_small_RNA/scripts/processing_data/trim_reads.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=trim
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

#trim_galore --illumina
ls ../data/raw_reads/*_R1_001.fastq.gz \
    | sort -u \
    | parallel "trim_galore -o ../data/raw_reads {}"
