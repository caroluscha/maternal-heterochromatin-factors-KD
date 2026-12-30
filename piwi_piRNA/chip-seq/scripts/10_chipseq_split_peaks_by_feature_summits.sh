#!/bin/bash
# Split each narrow peak set by feature, in priority order: TE > satellite > coding gene > intergenic,
# then make a 1bp summit BED for each split set (peak start + MACS3 summit offset, column 10)
# Organized from (summits): raw/piwi_chip/scripts/processing_data/narrowPeak2summitbed_sbatch.sh
# Organized from: raw/piwi_chip/scripts/processing_data/make_anno_beds4heatmaps_sbatch.sh
# STATUS: reviewed (Dec 30, 2026)
#Job name:
#SBATCH --job-name=make_anno_beds
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

bed_dir=$(readlink -f "../../../reference/annotations/feature_beds")
peaks_dir=$(readlink -f "../processed/peaks")

meta_path=$(readlink -f ../../../reference/metadata/piwi_metadata_chip_flybase.tsv)
readarray -t peaks_genotypes < <(awk -F '\t' 'NR > 1 {print $11}' "$meta_path" | sort -u)   # every condition in the sheet (09a calls peaks for all of them)
peaks_genotypes+=(control_master_emb_st4_H3K9me3 control_master_emb_st5_H3K9me3)            # control master peaks (09b)

# Narrow peaks only (broad peaks are not split)
# Run from piwi_piRNA/chip-seq/scripts/
# Input:  ../processed/peaks/<condition>_narrow/<condition>_narrow_peaks.narrowPeak (09a, 09b)
#         ../../../reference/annotations/feature_beds/ (RepeatMasker TEs, Repbase satellites, coding genes)
# Output: ../processed/peaks/<condition>_narrow/<condition>_{TE,satel,gene,intergenic}_assc_narrow_peaks.narrowPeak -> Fig 2C
#         ../processed/peaks/<condition>_narrow/<condition>_{TE,satel,gene,intergenic}_assc_narrow_summit.bed -> 11a (TE families), 12 (heatmap matrices)

for i in ${!peaks_genotypes[@]}
do
    geno="${peaks_genotypes[$i]}"
    peak_path="${peaks_dir}/${geno}_narrow/${geno}_narrow_peaks.narrowPeak"

    ## Make TE associated peaks bed
    TE_peaks="${peak_path/_narrow_peaks.narrowPeak/_TE_assc_narrow_peaks.narrowPeak}"
    bedtools intersect -a "${peak_path}" -b "${bed_dir}/dmel-all-chromosome-r6.61.fasta_rm_TE_only.sorted.bed" -u > "${TE_peaks}"

    echo "TE peaks done"

    ## Make satellite associated peaks bed
    satel_peaks="${peak_path/_narrow_peaks.narrowPeak/_satel_assc_narrow_peaks.narrowPeak}"
    bedtools intersect -a "${peak_path}" -b "${TE_peaks}" -v | bedtools intersect -a stdin -b "${bed_dir}/dmel-all-chromosome-r6.61_dmel_Repbase_satel_only.bed" -u > "${satel_peaks}"

    echo "satel peaks done"

    ## Make gene associated peaks bed
    gene_peaks="${peak_path/_narrow_peaks.narrowPeak/_gene_assc_narrow_peaks.narrowPeak}"
    bedtools intersect -a "${peak_path}" -b "${TE_peaks}" "${satel_peaks}" -v | bedtools intersect -a stdin -b "${bed_dir}/dmel-all-r6.61_coding_genes_only.bed" -u > "${gene_peaks}"

    echo "gene peaks done"

    ## Make intergentic associated peaks bed
    intergenic_peaks="${peak_path/_narrow_peaks.narrowPeak/_intergenic_assc_narrow_peaks.narrowPeak}"
    bedtools intersect -a "${peak_path}" -b "${TE_peaks}" "${satel_peaks}" "${gene_peaks}" -v > "${intergenic_peaks}"

    echo "intergenic peaks done"

    ## Summit BED for each feature-split peak set
    for split_peaks in "$TE_peaks" "$satel_peaks" "$gene_peaks" "$intergenic_peaks"; do
        awk -F'\t' 'BEGIN {OFS="\t"; OFMT="%.0f"} {summit=int($2+$10); print $1, summit, summit+1, $4, $5, $6}' \
            "$split_peaks" > "${split_peaks/_peaks.narrowPeak/_summit.bed}"
    done

    echo "all peaks and summits done for $geno"
    echo ""
done

