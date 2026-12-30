#!/bin/bash
# Feature density in genome windows: fraction of each window covered by each feature (bedtools coverage)
# Organized from: raw/scripts/processing_data/feat_density_gwindow_sbatch.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=featdensity_gwindow
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

# Run from reference/scripts/setup/
# Input:  ../../genomes/dmel-all-chromosome-r6.61.fasta.<10kb|20kb>.bed (setup 00)
#         ../../annotations/feature_beds/: TE-only and per-family BEDs (01b, 06), satellite and simple-repeat BEDs (07)
#         ../../annotations/: dmel-all-r6.61_exon.bed (setup 01, gene track), dmel-all-chromosome-r6.61.fasta_rm.bed (01b, all repeats)
# Output: ../../annotations/feat_density/dmel-all-chromosome-r6.61_<feature>_<window>_featdens.sorted.bed
#         (column 7 = fraction of the window covered) -> 20kb: Fig 1A (both papers), screen 3A, piwi S3; 10kb: screen Fig 2D-E

set -euo pipefail

### Directories ###
anno_dir=$(readlink -f "../../annotations")
bed_dir="$anno_dir/feature_beds"
feat_dens_dir=$(readlink -f "../../annotations/feat_density")
geno_dir=$(readlink -f "../../genomes")
mkdir -p "$feat_dens_dir"

### Define Variables ###
windows=(10kb 20kb)   # 20kb -> Fig 1A, 3A (screen) and piwi genome-wide figures; 10kb -> Fig 2D-E (matches the 10kb ANOVA cluster windows)
genomes=(dmel-all-chromosome-r6.61 dmel-all-chromosome-r6.61)
feat_beds=(
    dmel-all-chromosome-r6.61.fasta_rm_TE_only.sorted.bed  dmel-all-chromosome-r6.61_Helitron_only.bed  dmel-all-chromosome-r6.61_P_only.bed            dmel-all-chromosome-r6.61_Transib_only.bed
    dmel-all-chromosome-r6.61_Bel-Pao_only.bed             dmel-all-chromosome-r6.61_I_only.bed         dmel-all-chromosome-r6.61_PiggyBac_only.bed     dmel-all-chromosome-r6.61_dmel_Repbase_satel_only.bed
    dmel-all-chromosome-r6.61_CR1_only.bed                 dmel-all-chromosome-r6.61_Jockey_only.bed    dmel-all-chromosome-r6.61_R1_only.bed           dmel-all-chromosome-r6.61_dmel_Repbase_simp_rep_only.bed
    dmel-all-chromosome-r6.61_Copia_only.bed               dmel-all-chromosome-r6.61_Loa_only.bed       dmel-all-chromosome-r6.61_R2_only.bed           dmel-all-chromosome-r6.61_hAT_only.bed
    dmel-all-chromosome-r6.61_Gypsy_only.bed               dmel-all-chromosome-r6.61_MuDR_only.bed      dmel-all-chromosome-r6.61_Tc1-Mariner_only.bed  dmel-all-r6.61_exon.bed
    dmel-all-chromosome-r6.61.fasta_rm.bed
    )
feat_names=(
    all_TE Helitron P-element Transib
    Bel-Pao I-element PiggyBac satel
    CR1 Jockey R1 sim_rep
    Copia Loa R2 hAT
    Gypsy MuDR Tc1-Mariner exons
    all_rep

)
### Files ###

for j in "${!windows[@]}"
do
    window="${windows[$j]}"
    genome="${genomes[$j]}"
    geno_window_file=$(find "$geno_dir" -type f -name "${genome}.fasta.${window}.bed" -printf "%f\n")
    geno_window_path=${geno_dir}/${geno_window_file}

    for i in "${!feat_beds[@]}"
    do
        feat_bed="${feat_beds[$i]}"
        feat_name="${feat_names[$i]}"
        # the exon BED (setup 01) and all-repeat BED (01b) are in annotations/, the rest in feature_beds/
        if [ -e "${bed_dir}/${feat_bed}" ]; then feat_bed_path="${bed_dir}/${feat_bed}"; else feat_bed_path="${anno_dir}/${feat_bed}"; fi
        out_feat_dens_file="dmel-all-chromosome-r6.61_${feat_name}_${window}_featdens.sorted.bed"
        feat_dens_gwin_path="${feat_dens_dir}/${out_feat_dens_file}"

        echo ""
        echo "Genome window: $geno_window_path"
        echo "Feature annotation bed file: $feat_bed_path"
        echo "Feature Density Genome Window File: $feat_dens_gwin_path"

        bedtools coverage -a "$geno_window_path" -b "$feat_bed_path" | sort -k1,1 -k2,2n - >"$feat_dens_gwin_path"

        done
done
