#!/bin/bash
# BED intersections
# Organized from: raw/scripts/processing_data/bed_intersect.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=bed_inter
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

set -euo pipefail

### Directories ###
bed_dir=$(readlink -f "../../reference/annotations/feature_beds")
feat_dens_dir=$(readlink -f "../../reference/annotations/feat_density")
out_dir="$bed_dir"

### Files ###
gene_anno_file="dmel-all-r6.61_coding_genes_only.sorted.bed"
cluster_file="mel.chip.anova.cluster.bed"

cluster_path="${feat_dens_dir}/${cluster_file}"
gene_anno_path="${bed_dir}/${gene_anno_file}"

prefix="mel.chip.anova.cluster"

for k in 0 1 2 3 4; do
    echo "Processing cluster ${k}..."

    # 1) windows belonging to this cluster
    win_bed="${feat_dens_dir}/${prefix}${k}.windows.bed"
    awk -v k="$k" 'BEGIN{OFS="\t"} $4 == k' "$cluster_path" > "$win_bed"

    # 2) genes overlapping at least one window in this cluster (each gene reported once)
    genes_bed="${out_dir}/${prefix}${k}.genes.bed"
    bedtools intersect -a "$gene_anno_path" -b "$win_bed" -u > "$genes_bed"

    # 3) full pairing: which gene hit which window, plus bp of overlap
    bedtools intersect -a "$gene_anno_path" -b "$win_bed" -wo \
        > "${out_dir}/${prefix}${k}.genes_x_windows.tsv"

    # 4) plain list of gene names (assumes name is column 4 of the gene bed)
    gene_list="${out_dir}/${prefix}${k}.gene_list.txt"
    cut -f4 "$genes_bed" | sort -u > "$gene_list"

    echo "  cluster ${k}: $(wc -l < "$win_bed") windows, $(wc -l < "$gene_list") genes"
done