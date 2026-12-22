#!/bin/bash
# Mean coverage of small RNAs
# Organized from: raw/piwi_small_RNA/scripts/processing_data/runCoverageMean_smallRNA_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=cov
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail
# ---- merged from helper script run_coverage_mean.sh ----
# general use for mapping reads
#bedtools v2.30.0

# Stop the whole script on CTRL+C
int_handler()
{
    echo "Interrupted."
    # Kill the parent process of the script.
    kill $PPID
    exit 1
}
trap 'int_handler' INT

runCoverageMean () {

    ## usage: runCoverage SORTED.BAM#WINDOWFILE#WINDOWSIZE#WORKINGDIRECTORY#GENOMEDIRECTORY
    input=$1
    bam_in=$( echo $1 | cut -f 1 -d '#') ## input sorted bam file
    win_file=$( echo $1 | cut -f 2 -d '#') ## bed window file
    win_size=$( echo $1 | cut -f 3 -d '#') ## window size used to make output directory and file. ie 10kb, 1bp, 100bp, wholerepeat
    work_dir=$( echo $1 | cut -f 4 -d '#') ## working directory
    geno_dir=$( echo $1 | cut -f 5 -d '#') ## genome directory
    geno_fai=$( echo $1 | cut -f 6 -d '#') ## genome faidx file for -sorted option
    bam_dir=$(echo $1 | cut -f 7 -d '#')

    mkdir -p ${work_dir}/counts
    mkdir -p ${work_dir}/counts/${win_size}

    out_dir=${work_dir}/counts/${win_size} ##bed file output directory
    inBam=${bam_dir}/${bam_in} ## input bam file path
    outBed=${out_dir}/${bam_in//.sorted.bam/}.${win_size}.temp_meancov.bed ## temp output file and path
    sortedBed=${out_dir}/${bam_in//.sorted.bam/}_${win_size}_sorted_meancov.bed ## final sorted output bed path
    windows=${geno_dir}/${win_file} ## genome window file path
    fai=${geno_dir}/${geno_fai} ## genome fai file path

    #Do the double-check to make sure everything is named correctly and directs OK
    echo "Making counts for this bam file: $inBam"
    echo "Using this window: $windows"
    echo "The output file will be named: $outBed"
    echo "The sorted file will be named: $sortedBed"

    echo ""
    echo ""

    # compute the counts for each bam file
    bedtools coverage -g $fai -a $windows -b $inBam -mean -sorted > $outBed
    sort -k1,1 -k2,2n $outBed > $sortedBed
    rm $outBed

}
export -f runCoverageMean

### USAGE ###
### sample_name_type.mappedtospecies.sorted.bam#windowSizeInKb
### runCounts adult_XO_rep1_input.mappedtodmel.sorted.bam#5

### ADVANCED USAGE ###
### Use GNU Parallel to get counts of N samples at a time on multiple cores
### parallel -j N runCounts ::: list of samples
### Do not exceed # of cores on the node. i.e. N < available CPUs

#example run
#parallel -j 4 runCounts ::: adult_XXY_2_input.mappedtodmel.sorted.bam#5 adult_XYY_1_input.mappedtodpse.sorted.bam#5 adult_XXY_2_input.mappedtodmel.sorted.bam#10 adult_XYY_1_input.mappedtodpse.sorted.bam#10
# ---- end of run_coverage_mean.sh ----
win_sizes=(1bp) #can add multiple window sizes

work_dir=$(readlink -f "$PWD/../../")
bam_dir=$(readlink -f ../processed/mapped)
geno_dir=$(readlink -f ../../reference/genomes)
meta_dir=$(readlink -f ../../reference/metadata)
out_bed_dir=../processed/counts/

#chip_meta=piwi_metadata_chip.tsv
#chip_meta=piwi_metadata_chip_piwi_nos_only.tsv
#chip_meta=piwi_metadata_chip_filteredV4.tsv
chip_meta=piwi_metadata_chip_flybase.tsv
chip_meta_path="$meta_dir/$chip_meta"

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
    out_bed_dir="../processed/counts/${win_size}"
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

