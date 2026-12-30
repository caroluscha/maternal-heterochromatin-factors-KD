#!/bin/bash
# 1bp piRNA coverage along each TE consensus (was step 13; runs before 11b)
# Organized from: raw/piwi_small_RNA/scripts/processing_data/runCoverageMean_smallRNA_sbatch.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=cov
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail
# Run from piwi_piRNA/small-rna-seq/scripts/
# Mean coverage of 23-30 nt reads at every TE consensus position (1bp windows, + strand), both strands, plus (-s) and minus (-S)
# Input:  ../processed/genome_alignments/<lib>_ncRNAfiltered_mappedtodmel_transposon_sequence_set_23_30bp_filtered.sorted.bam (04)
#         ../../../reference/annotations/dmel_transposon_sequence_set.fasta.fai, .fasta.1bp.stranded.bed (setup 00)
# Output: ../processed/genome_coverage/1bp/<bam stem>{,_plus,_minus}_1bp_sorted_meancov.bed -> 11b
win_sizes=(1bp) #can add multiple window sizes

bam_dir=$(readlink -f ../processed/genome_alignments)
geno_dir=$(readlink -f ../../../reference/annotations)   # TE consensus .fai and 1bp stranded windows (setup 00)


readarray -t sorted_bam < <(find "$bam_dir" -type f -name "*_ncRNAfiltered_mappedtodmel_transposon_sequence_set_23_30bp_filtered.sorted.bam" ! -name "*_hybrid_genome*" -printf "%f\n")

for h in ${!sorted_bam[@]}
do

	bam=${sorted_bam[$h]}
    bam_path="${bam_dir}/${bam}"
	geno="dmel_transposon_sequence_set"
	geno_fai="${geno}.fasta.fai"
    geno_fai_path=${geno_dir}/${geno_fai}

    for i in ${!win_sizes[@]}
    do
	win_size=${win_sizes[$i]}
    out_bed_dir="../processed/genome_coverage/${win_size}"
    mkdir -p ${out_bed_dir}
    geno_wind="${geno}.fasta.${win_size}.stranded.bed"
	geno_wind_path=$(find "$geno_dir" -maxdepth 1 -type f -name "$geno_wind" -printf "%p\n" -quit)

    out_bed="${bam%.sorted.bam}_${win_size}_sorted_meancov.bed"
    out_bed_path="${out_bed_dir}/${out_bed}"

    out_bed_plus="${bam%.sorted.bam}_plus_${win_size}_sorted_meancov.bed"
    out_bed_path_plus="${out_bed_dir}/${out_bed_plus}"

    out_bed_minus="${bam%.sorted.bam}_minus_${win_size}_sorted_meancov.bed"
    out_bed_path_minus="${out_bed_dir}/${out_bed_minus}"

	echo "input bam file: $bam_path"
	echo "genome fai file: $geno_fai"
	echo "window file: $geno_wind_path"
    echo "output bed file(both strands): $out_bed_path"
    echo "output bed file(plus strands): $out_bed_path_plus"
    echo "output bed file(minus strands): $out_bed_path_minus"
	echo ""

	bedtools coverage -g "$geno_fai_path" -a "$geno_wind_path" -b "$bam_path" -mean -sorted | sort -k1,1 -k2,2n > "$out_bed_path" #both strands
    bedtools coverage -g "$geno_fai_path" -a "$geno_wind_path" -b "$bam_path" -mean -sorted -s | sort -k1,1 -k2,2n > "$out_bed_path_plus" #plus strand
    bedtools coverage -g "$geno_fai_path" -a "$geno_wind_path" -b "$bam_path" -mean -sorted -S | sort -k1,1 -k2,2n > "$out_bed_path_minus" #minus strand

    done
done

