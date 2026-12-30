#!/bin/bash
# Map H3K9me3 peaks that overlap TE insertions onto TE consensus coordinates
# Organized from: raw/piwi_chip/scripts/processing_data/peak_on_TEcon.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=te_peak_map
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

# Run from piwi_piRNA/chip-seq/scripts/
# Input:  ../processed/peaks/<group>_narrow/<group>_narrow_peaks.narrowPeak (09a, 09b)
#         ../../../reference/annotations/dmel-all-chromosome-r6.61_rm_parsed.bed (setup 12: TE insertions with consensus coordinates)
# Output: ../processed/peaks/peaks_overlap/<group>_narrow_peaks_over_TEs.bed
#         ../../../reference/tables/<group>_narrow_peaks_overlap_mapped_TEcon_peaks.tsv (14b) -> Fig 3F-G

set -euo pipefail

peak_groups=("control_master_emb_st4_H3K9me3" "piwi_emb_st4_H3K9me3")   # the two peak sets in Fig 3F-G
TE_BED="../../../reference/annotations/dmel-all-chromosome-r6.61_rm_parsed.bed"
calc_coords="./14b_chipseq_calculate_TE_consensus_coords.R"
mkdir -p ../processed/peaks/peaks_overlap


for peak_geno in "${peak_groups[@]}"; do
    PEAKS_BED="../processed/peaks/${peak_geno}_narrow/${peak_geno}_narrow_peaks.narrowPeak"
    INTERSECT_OUT="../processed/peaks/peaks_overlap/${peak_geno}_narrow_peaks_over_TEs.bed"
    FINAL_OUT="../../../reference/tables/${peak_geno}_narrow_peaks_overlap_mapped_TEcon_peaks.tsv"
    # Step 1: peaks x TE insertions
    bedtools intersect -a "$PEAKS_BED" -b "$TE_BED" -wo > "$INTERSECT_OUT"
    # Step 2: consensus coordinates of each overlap
    Rscript "$calc_coords" "$INTERSECT_OUT" "$FINAL_OUT"
done
