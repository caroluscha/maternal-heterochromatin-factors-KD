#!/bin/bash
# Read counts in genome windows
# Organized from: raw/piwi_chip/scripts/processing_data/runCounts_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=cov
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=12
#SBATCH --time=100:00:00

### usage: runCoverage SORTED.BAM#WINDOWFILE#WINDOWSIZE#WORKINGDIRECTORY#GENOMEDIRECTORY
# ---- merged from helper script run_coverage_counts.sh ----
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

runCounts () {

    ## usage: runCoverage SORTED.BAM#WINDOWFILE#WINDOWSIZE#WORKINGDIRECTORY#GENOMEDIRECTORY
    input=$1
    bam_in=$( echo $1 | cut -f 1 -d '#') ## input sorted bam file
    win_file=$( echo $1 | cut -f 2 -d '#') ## bed window file
    win_size=$( echo $1 | cut -f 3 -d '#') ## window size used to make output directory and file. ie 10kb, 1bp, 100bp, wholerepeat
    work_dir=$( echo $1 | cut -f 4 -d '#') ## working directory
    geno_dir=$( echo $1 | cut -f 5 -d '#') ## genome directory
    geno_fai=$( echo $1 | cut -f 6 -d '#') ## genome faidx file for -sorted option

    mkdir -p ${work_dir}/counts
    mkdir -p ${work_dir}/counts/${win_size}

    out_dir=${work_dir}/counts/${win_size} ##bed file output directory
    inBam=${work_dir}/mapped/${bam_in} ## input bam file path
    outBed=${out_dir}/${bam_in//.sorted.bam/}.${win_size}.temp_counts.bed ## temp output file and path
    sortedBed=${out_dir}/${bam_in//.sorted.bam/}_${win_size}_sorted_counts.bed ## final sorted output bed path
    windows=${geno_dir}/${win_file} ## genome window file path
    fai=${geno_dir}/${geno_fai}
    #Do the double-check to make sure everything is named correctly and directs OK
    echo "Making counts for this bam file: $inBam"
    echo "Using this window: $windows"
    echo "The output file will be named: $outBed"
    echo "The sorted file will be named: $sortedBed"

    echo ""
    echo ""

    # compute the counts for each bam file
    bedtools coverage -g $fai -a $windows -b $inBam -counts -sorted > $outBed
    sort -k1,1 -k2,2n $outBed > $sortedBed
    rm $outBed

}
export -f runCounts

### USAGE ###
### sample_name_type.mappedtospecies.sorted.bam#windowSizeInKb
### runCounts adult_XO_rep1_input.mappedtodmel.sorted.bam#5

### ADVANCED USAGE ###
### Use GNU Parallel to get counts of N samples at a time on multiple cores
### parallel -j N runCounts ::: list of samples
### Do not exceed # of cores on the node. i.e. N < available CPUs

#example run
#parallel -j 4 runCounts ::: adult_XXY_2_input.mappedtodmel.sorted.bam#5 adult_XYY_1_input.mappedtodpse.sorted.bam#5 adult_XXY_2_input.mappedtodmel.sorted.bam#10 adult_XYY_1_input.mappedtodpse.sorted.bam#10
# ---- end of run_coverage_counts.sh ----
win_sizes=(100kb) #can add multiple window sizes

work_dir=$(readlink -f "$PWD/../../")
bam_dir=$(readlink -f ../processed/mapped)
geno_dir=$(readlink -f ../../reference/genomes)
meta_dir=$(readlink -f ../../reference/metadata)

chip_meta=piwi_metadata_chip.tsv
chip_meta_path="$meta_dir/$chip_meta"

readarray -t sorted_bam < <(find "$bam_dir" -type f -name "*.sorted.bam" ! -name "*.bai" -printf "%f\n")

inpt_all=()

for h in ${!win_sizes[@]}
do
    win_size=${win_sizes[$h]}
    for i in ${!sorted_bam[@]}
    do
	bam=${sorted_bam[$i]}
	win1=${bam/*mappedto/}
	win2=${win1/.sorted.bam/}
	win_file=$(find "$geno_dir" -maxdepth 1 -type f -name "${win2}.fasta.${win_size}.bed" -printf "%f\n" -quit)
	geno_fai=$(find "$geno_dir" -maxdepth 1 -type f -name "${win2}.fasta.fai" -printf "%f\n" -quit)
	for check in win_file geno_fai
	 do
        if [[ -z "${!check}" ]]
		then
        echo "ERROR: $check not found for bam '${bam}' (genome window=${win_file]}, genome fai=${geno_fai})" >&2
        exit 1
    fi
	done
	inpt=${bam}#${win_file}#${win_size}#${work_dir}#${geno_dir}#${geno_fai}
	echo $inpt
	echo "bam: $bam"
	echo "working directory: $work_dir"
	echo $win1
	echo "genome name: $win2"
	echo "genome windows: $win_file"
	echo "genome fai: $geno_fai"
	echo ""
	inpt_all+=("$inpt")
	#runCounts $inpt
    done
done

#parallel -j 2 --halt soon,fail=1 runCounts ::: "${inpt_all[@]}"

