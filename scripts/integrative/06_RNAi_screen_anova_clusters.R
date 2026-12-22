# RNAi screen: ANOVA clusters
# Organized from: raw/scripts/processing_data/RNAi_screen_check_anova_clusters.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)

### Directories ###

anno_dir <- "../../reference/annotations/feat_density/"
cov_dir <- "../../chip-seq/processed/counts/"

### Files ###
cluster_file <- "mel.chip.anova.cluster.bed"