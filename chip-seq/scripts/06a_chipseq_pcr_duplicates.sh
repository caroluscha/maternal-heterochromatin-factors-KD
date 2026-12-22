#!/bin/bash
# PCR duplicate metrics (Picard MarkDuplicates)
# Organized from: raw/piwi_chip/scripts/processing_data/get_pcrdups_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=pcr_dups
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

set -euo pipefail

bam_dir=$(readlink -f "../processed/mapped")
mkdir -p "${bam_dir}/bam_stats"

bam_stats_dir="${bam_dir}/bam_stats"
mkdir -p "${bam_stats_dir}/dup_metrics"

readarray -t bam_files< <(find "$bam_dir" -maxdepth 1 -type f -name "*sorted.bam" ! -name "*.bai")
picard="picard.jar"

for bam in "${bam_files[@]}"
do
    sample=$(basename "$bam" .sorted.bam)
    out_bam="${bam_dir}/${sample}.markdup.bam"
    dup_metrics="${bam_stats_dir}/dup_metrics/${sample}.dup_metrics.txt"
    java -jar $picard MarkDuplicates \
    I="$bam" \
    O="$out_bam" \
    M="$dup_metrics" \
    VALIDATION_STRINGENCY=SILENT
done

# ---- summarize duplication metrics across samples ----
summary_tsv="${bam_stats_dir}/dup_summary.tsv"
printf "sample\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE\n" > "$summary_tsv"

for f in "${bam_stats_dir}/dup_metrics/"*.dup_metrics.txt; do
    sample=$(basename "$f" .dup_metrics.txt)
    # Grab the first data line after the LIBRARY header (skips comments/# and the header row)
    awk 'BEGIN{FS="\t"; OFS="\t"}
         $1!~/^#/ && $1!="LIBRARY" && NF>=9 {print "'"$sample"'", $9, $8; exit}' "$f" \
         >> "$summary_tsv"
done

echo "Wrote summary: $summary_tsv"