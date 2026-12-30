#!/bin/bash
# Call narrow and broad peaks per group (MACS3)
# Organized from: raw/piwi_chip/scripts/processing_data/callpeaks_sbatch.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=callpeaks
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

source "$(conda info --base)"/etc/profile.d/conda.sh
conda activate macs3_env

# Run from maternal_factors_screen/chip-seq/scripts/
# Pools the replicate ChIP and input BAMs of each condition (column 11 of the metadata sheet) and calls peaks with MACS3
# Input:  ../processed/genome_alignments/<lib>_mappedtodmel-all-chromosome-r6.61.sorted.bam (03)
# Output: ../processed/peaks/<condition>_narrow/<condition>_narrow_peaks.narrowPeak (+ summits) -> 11, Fig 4C
#         ../processed/peaks/<condition>_broad/<condition>_broad_peaks.broadPeak

bam_dir=$(readlink -f "../processed/genome_alignments")
meta_path=$(readlink -f ../../../reference/metadata/piwi_metadata_chip_flybase.tsv)
bam_suffix="_mappedtodmel-all-chromosome-r6.61.sorted.bam"

readarray -t peaks_groups < <(awk -F '\t' 'NR > 1 {print $11}' "$meta_path" | sort -u)

# bam_paths COLUMN GROUP: BAM paths of the ChIPs (column 1) or inputs (column 2) of one condition; stops if one is missing
bam_paths () {
    awk -F '\t' -v col="$1" -v grp="$2" '$11 == grp {print $col}' "$meta_path" | while read -r name; do
        f="$bam_dir/${name}${bam_suffix}"
        [[ -f "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
        echo "$f"
    done
}

for peak_group in "${peaks_groups[@]}"; do
    out_dir="../processed/peaks/$peak_group"
    chip_list=$(bam_paths 1 "$peak_group")
    input_list=$(bam_paths 2 "$peak_group")
    readarray -t chip_files <<< "$chip_list"
    readarray -t input_files <<< "$input_list"
    echo "$peak_group: ${#chip_files[@]} ChIP, ${#input_files[@]} input"

    macs3 callpeak --format BAMPE -g 1.3e8 --outdir "${out_dir}_narrow" -n "${peak_group}_narrow" \
        -t "${chip_files[@]}" -c "${input_files[@]}" --call-summits --qvalue 0.05
    macs3 callpeak --format BAMPE -g 1.3e8 --outdir "${out_dir}_broad" -n "${peak_group}_broad" \
        -t "${chip_files[@]}" -c "${input_files[@]}" --broad --qvalue 0.05 --broad-cutoff 0.1
done
