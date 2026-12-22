#!/bin/bash
# Make heatmaps
# Organized from: raw/piwi_chip/scripts/processing_data/make_heatmap_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=make_heatmap
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=12
#SBATCH --time=100:00:00

Rscript make_peak_heatmap.R