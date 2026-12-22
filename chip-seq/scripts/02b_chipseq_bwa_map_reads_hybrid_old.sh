#!/bin/bash
# Older version of 02a (bwa mem to SAM via run_mapping.sh)
# Organized from: raw/piwi_chip/scripts/processing_data/runMapping_sbatch_bwa.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=map_bwa
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

#work_dir=$(readlink -f "$PWD/../../")
### Make temp folders
LOCAL_TMP="/tmp/${USER}_${SLURM_JOB_ID}"
mkdir -p "$LOCAL_TMP"
echo "temp folder: $LOCAL_TMP"

temp_reads_dir="${LOCAL_TMP}/reads"
mkdir -p "${temp_reads_dir}"
temp_geno_dir="${LOCAL_TMP}/genomes"
mkdir -p "${temp_geno_dir}"
temp_out_sam="${LOCAL_TMP}/mapped"
mkdir -p "${temp_out_sam}"

reads_dir=$(readlink -f ../data/raw_reads/)
geno_dir=$(readlink -f ../../reference/genomes)
mkdir -p "../processed/mapped"
out_dir=$(readlink -f "../processed/mapped")
meta_dir=$(readlink -f ../../reference/metadata)
#chip_meta=piwi_metadata_chip_piwi_hp1a_controls_only.tsv
chip_meta=piwi_metadata_chip_piwi_hp1a_controls_only.tsv
chip_meta_path="$meta_dir/$chip_meta"

export geno_dir reads_dir out_dir temp_reads_dir temp_geno_dir temp_out_sam LOCAL_TMP

tasks_file="bwa_tasks.tmp"
awk -F '\t' 'NR > 1 {print $1, $8, $9}' "$chip_meta_path" > "$tasks_file"    # Chip samples
awk -F '\t' 'NR > 1 {print $2, $8, $9}' "$chip_meta_path" >> "$tasks_file"   # Input samples

echo "Pre-copying genome files and BWA indices to $LOCAL_TMP..."
awk '{print $2"_"$3"_hybrid_genome.fasta"}' "$tasks_file" | sort | uniq | while read gen_name; do
    # The asterisk ensures we grab .fasta along with .bwt, .sa, .pac, etc.
    find "$geno_dir" -maxdepth 1 -type f -name "${gen_name}*" -exec cp {} "$temp_geno_dir/" \;
done
echo "Genomes copied."

######################################
run_mapping() {
    # Receive arguments passed by Parallel
    local file_id=$1
    local g1=$2
    local g2=$3
    local geno_dir=$4
    local reads_dir=$5
    local out_dir=$6

    # Construct file paths
    genome_name="${g1}_${g2}_hybrid_genome.fasta"
    temp_genome="${temp_geno_dir}/${genome_name}"
    genome=$(find "$geno_dir" -maxdepth 1 -type f -name "$genome_name" -printf "%p\n" -quit)

    fasta1=$(find "$reads_dir" -maxdepth 1 -type f -name "${file_id}_S*val_1*.f*q*" -printf "%p\n" -quit)
    fasta2=$(find "$reads_dir" -maxdepth 1 -type f -name "${file_id}_S*val_2*.f*q*" -printf "%p\n" -quit)

    # Check if files exist before starting

    if [[ ! -f $temp_genome || -z $fasta1 || -z $fasta2 ]]; then
        echo "ERROR: Missing files for $file_id"
        return 1
    fi

    # if [[ -z $genome || -z $fasta1 || -z $fasta2 ]]; then
    #     echo "ERROR: Missing files for $file_id"

    #     return 1
    # fi

    temp_f1="${temp_reads_dir}/$(basename "$fasta1")"
    temp_f2="${temp_reads_dir}/$(basename "$fasta2")"
    temp_sam="${temp_out_sam}/${file_id}_mappedto${genome_name/.fasta/}.sam"

    out_sam="${out_dir}/${file_id}_mappedto${genome_name/.fasta/}.sam"

    echo "Starting: $file_id"

    # Copy reads to local solid-state storage
    cp "$fasta1" "$temp_f1"
    cp "$fasta2" "$temp_f2"

    echo "genome:${genome}"
    echo "fasta1:$fasta1"
    echo "fasta2:$fasta2"
    echo "output sam:${out_sam}"
    echo ""
    echo "TEMP FILES"
    echo "temp read1: $temp_f1"
    echo "temp read2: $temp_f2"
    echo "temp genome: $temp_genome"
    echo "temp_sam: $temp_sam"
    echo ""
    echo "Starting: $file_id"

    # Run BWA with 6 threads.
    # Since we run 4 jobs at once (4 * 6 = 24), we use the whole node.
    #bwa mem -t 6 "$genome" "$fasta1" "$fasta2" > "$out_sam"

    ### temp folder bwa command
    bwa mem -t 6 "$temp_genome" "$temp_f1" "$temp_f2" > "$temp_sam"

    if cp "$temp_sam" "$out_sam"; then
        echo "Successfully copied $file_id to scratch. Cleaning up local temp files..."
        rm "$temp_f1" "$temp_f2" "$temp_sam"
    else
        echo "ERROR: Network drop while copying $file_id back! Temp files kept in $LOCAL_TMP"
    fi

    echo "Finished: $file_id"
}
export -f run_mapping
#######################################

parallel --jobs 4 --colsep ' ' \
    run_mapping {1} {2} {3} "$geno_dir" "$reads_dir" "$out_dir" :::: "$tasks_file"

rm "$tasks_file"
rm -rf "$LOCAL_TMP"

# #sbatch script to map reads needs run_mapping.sh
# #runMapping FASTQ1#FASTQ2#PREFIX#GENOMEFILE#WORKINGDIRECTORY#GENOMEDIRECTORY
# work_dir=$(readlink -f "$PWD/../../")
# reads_dir=$(readlink -f ../data/raw_reads)
# meta_dir=$(readlink -f ../../reference/metadata)
# chip_meta=piwi_metadata_chip_piwi_hp1a_controls_only.tsv
# chip_meta_path="$meta_dir/$chip_meta"
# readarray -t chip_files < <(awk -F '\t' 'NR > 1 {print $1}' "$chip_meta_path")
# readarray -t input_files < <(awk -F '\t' 'NR > 1 {print $2}' "$chip_meta_path")
# files=("${chip_files[@]}" "${input_files[@]}")

# mkdir -p ../processed/mapped
# readarray -t genome1 < <(awk -F '\t' 'NR > 1 {print $8}' "$chip_meta_path")
# genome1=("${genome1[@]}" "${genome1[@]}")
# readarray -t genome2 < <(awk -F '\t' 'NR > 1 {print $9}' "$chip_meta_path")
# genome2=("${genome2[@]}" "${genome2[@]}")

# inpt_all=()
# for i in ${!files[@]}
# do
#     genome_name="${genome1[$i]}_${genome2[$i]}_hybrid_genome.fasta"
#     genome=$(find "$geno_dir" -maxdepth 1 -type f -name "$genome_name" -printf "%f\n" -quit)

#     #genome="dmel_transposon_sequence_set.fasta"
#     file=${files[$i]}
#     fasta1=$(find "$reads_dir" -maxdepth 1 -type f -name "${file}_S*val_1*.f*q*" -printf "%f\n" -quit)
#     fasta2=$(find "$reads_dir" -maxdepth 1 -type f -name "${file}_S*val_2*.f*q*" -printf "%f\n" -quit)
#     prefix=${file}
#     inpt=${fasta1}#${fasta2}#${prefix}#${genome}#${work_dir}#${geno_dir}
#     if [[ -z $genome || -z $fasta1 || -z $fasta2 ]]; then
# 	echo "ERROR: missing file(s) for sample '$file'"
# 	echo "  genome: $genome"
# 	echo "  fasta1: $fasta1"
# 	echo "  fasta2: $fasta2"
# 	exit 1

#     fi
#     echo "genome:${genome}"
#     echo "inpt:$inpt"
#     echo "fasta1:$fasta1"
#     echo "fasta2:$fasta2"
#     echo "prefix:$prefix"
#     echo ""
#     inpt_all+=("$inpt")
#     #runMapping $inpt
# done

# parallel --halt soon,fail=1 runMapping ::: "${inpt_all[@]}"

