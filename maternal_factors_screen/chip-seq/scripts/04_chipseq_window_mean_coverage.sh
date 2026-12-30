#!/bin/bash
# Mean coverage in genome windows (bedtools coverage -mean) and D. mel 1bp coverage bigWigs (deepTools bamCoverage)
# Organized from: raw/piwi_chip/scripts/processing_data/runCoverageMean_test_sbatch.sh
# STATUS: reviewed (Dec 29, 2026)
# Job name:
#SBATCH --job-name=cov
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

# Run from maternal_factors_screen/chip-seq/scripts/
# Input:  ../processed/genome_alignments/<lib>_mappedto<genome>.sorted.bam (+ .bai) from 03,
#         for D. melanogaster and both spike-in genomes
#         ../../../reference/genomes/<genome>.fasta.fai and <genome>.fasta.<win>.bed (100kb, 20kb, 10kb, 1kb)
# Output: ../processed/genome_coverage/<win>/<lib>_mappedto<genome>_<win>_sorted_meancov.bed
#           D. mel and spike-ins at 100kb / 20kb / 10kb / 1kb
#           100kb -> 06 median coverage; 20kb -> 07a enrichment (Fig 1A, 3A); 10kb -> 07a per-library enrichment (Fig S1-S2) and Fig S3-S4; 1kb (D. mel + spike-in) -> Kevin's QQ normalization (09a/b, Fig 2B-C)
#         ../processed/genome_coverage/1bp/<lib>_mappedtodmel-all-chromosome-r6.61_1bp_meancov.bw (D. mel only) -> 07b (heatmaps)

set -euo pipefail

# deepTools (bamCoverage) environment, same as 07b/08b
source "$(conda info --base)"/etc/profile.d/conda.sh
conda activate deeptools_env

export LOCAL_TMP="/tmp/${USER}_${SLURM_JOB_ID}"
mkdir -p "$LOCAL_TMP"
trap 'rm -rf "$LOCAL_TMP"' EXIT

work_dir=$(readlink -f ../processed)
bam_dir=$(readlink -f ../processed/genome_alignments)
geno_dir=$(readlink -f ../../../reference/genomes)

target_genome="dmel-all-chromosome-r6.61"
genomes=("$target_genome" "dalbomicans_03" "D.miranda_PacBio2.1")
export target_genome
# Windows: same for D. mel and the spike-ins
wins_for () { echo "100kb 20kb 10kb 1kb"; }
export -f wins_for

# All split BAMs from 03 (target and spike-in); hybrid BAMs from 02 are skipped
sorted_bam=()
for genome in "${genomes[@]}"; do
    readarray -t found < <(find "$bam_dir" -maxdepth 1 -type f -name "*_mappedto${genome}.sorted.bam" -printf "%f\n")
    sorted_bam+=("${found[@]}")
done

# bedtools coverage -sorted needs the window BED and the BAM in the same contig order as the .fai.
# check_bed_order: every window contig is in the .fai, contigs appear in .fai order, starts increase within a contig
check_bed_order () {
    awk -F '\t' 'NR==FNR {rank[$1]=FNR; next}
        !($1 in rank) {print "contig " $1 " not in .fai"; exit 1}
        rank[$1] < last || (rank[$1] == last && $2 < prev) {print "out of .fai order at line " FNR ": " $1 ":" $2; exit 1}
        {last=rank[$1]; prev=$2}' "$1" "$2"
}
# check_bam_order: the BAM header contigs (@SQ) are listed in the same order as the .fai
check_bam_order () {
    diff -q <(cut -f1 "$1") <(samtools view -H "$2" | awk -F '\t' '$1=="@SQ" {sub("SN:","",$2); print $2}') > /dev/null \
        || { echo "BAM contig order does not match .fai"; return 1; }
}
export -f check_bam_order

# Copy genome index and window files to local SSD once, checking window order
for genome in "${genomes[@]}"; do
    fai_file="${geno_dir}/${genome}.fasta.fai"
    [[ -f "$fai_file" ]] && cp "$fai_file" "$LOCAL_TMP/" || { echo "ERROR: Missing $fai_file" >&2; exit 1; }
    for win in $(wins_for "$genome"); do
        bed_file="${geno_dir}/${genome}.fasta.${win}.bed"
        [[ -f "$bed_file" ]] && cp "$bed_file" "$LOCAL_TMP/" || { echo "ERROR: Missing $bed_file" >&2; exit 1; }
        check_bed_order "$fai_file" "$bed_file" || { echo "ERROR: $bed_file is not in the order of $fai_file" >&2; exit 1; }
    done
done

process_bam () {
    local bam_in="$1"
    local bam_dir="$2"
    local work_dir="$3"
    local win1="${bam_in/*mappedto/}"
    local genome_name="${win1/.sorted.bam/}"
    local prefix="${bam_in//.sorted.bam/}"

    local task_tmp="${LOCAL_TMP}/${bam_in}"
    mkdir -p "$task_tmp"
    local tmp_inBam="${task_tmp}/${bam_in}"
    local tmp_fai="${LOCAL_TMP}/${genome_name}.fasta.fai"
    cp "${bam_dir}/${bam_in}" "$tmp_inBam"
    cp "${bam_dir}/${bam_in}.bai" "${tmp_inBam}.bai"
    check_bam_order "$tmp_fai" "$tmp_inBam" || { echo "ERROR: $bam_in contig order does not match ${genome_name}.fasta.fai" >&2; return 1; }

    # Mean coverage per window
    for win_size in $(wins_for "$genome_name"); do
        local out_dir="${work_dir}/genome_coverage/${win_size}"
        mkdir -p "$out_dir"
        local tmp_sortedBed="${task_tmp}/${prefix}_${win_size}_sorted_meancov.bed"
        bedtools coverage -g "$tmp_fai" -a "${LOCAL_TMP}/${genome_name}.fasta.${win_size}.bed" -b "$tmp_inBam" -mean -sorted \
            | sort -S 4G -T "$task_tmp" -k1,1 -k2,2n > "$tmp_sortedBed"
        cp "$tmp_sortedBed" "${out_dir}/${prefix}_${win_size}_sorted_meancov.bed"
    done

    # 1bp coverage bigWig straight from the BAM (raw depth, no normalization, reads not extended); D. mel only
    if [[ "$genome_name" == "$target_genome" ]]; then
        local bw_dir="${work_dir}/genome_coverage/1bp"
        mkdir -p "$bw_dir"
        local tmp_outBw="${task_tmp}/${prefix}_1bp_meancov.bw"
        bamCoverage -b "$tmp_inBam" -o "$tmp_outBw" --binSize 1 --normalizeUsing None -p 6
        cp "$tmp_outBw" "${bw_dir}/${prefix}_1bp_meancov.bw"
    fi

    rm -rf "$task_tmp"
}
export -f process_bam

# 4 BAMs at a time
parallel --line-buffer -j 4 --halt soon,fail=1 process_bam {} "$bam_dir" "$work_dir" ::: "${sorted_bam[@]}"
