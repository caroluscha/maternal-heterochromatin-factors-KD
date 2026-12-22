#!/bin/bash
# Alternative: split reads between genomes with BBSplit (stage 4 samples)
# Organized from: raw/piwi_chip/scripts/processing_data/map_reads_bbsplit_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=bbsplit
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

set -euo pipefail

source "$(conda info --base)"/etc/profile.d/conda.sh
conda activate bbtools_env

### Make Master Temp Folders
LOCAL_TMP="/tmp/${USER}_${SLURM_JOB_ID}"
mkdir -p "$LOCAL_TMP"

temp_geno_dir="${LOCAL_TMP}/genomes"
mkdir -p "${temp_geno_dir}"

# Directory Setup
reads_dir=$(readlink -f ../data/raw_reads/)
geno_dir=$(readlink -f ../../reference/genomes)
mkdir -p "../processed/mapped_bbsplit"
out_dir=$(readlink -f "../processed/mapped_bbsplit")
meta_dir=$(readlink -f ../../reference/metadata)

chip_meta=piwi_metadata_chip_st4_only.tsv
chip_meta_path="$meta_dir/$chip_meta"

export geno_dir reads_dir out_dir temp_geno_dir LOCAL_TMP

# Generate tasks file matching the genome columns in your TSV
tasks_file="bbsplit_tasks.tmp"
awk -F '\t' 'NR > 1 {print $1, $8, $9}' "$chip_meta_path" > "$tasks_file"    # Chip samples
awk -F '\t' 'NR > 1 {print $2, $8, $9}' "$chip_meta_path" >> "$tasks_file"   # Input samples

echo "Pre-copying separate genome fasta files to $LOCAL_TMP..."
awk '{print $2".fasta\n"$3".fasta"}' "$tasks_file" | sort | uniq | while read gen_name; do
    find "$geno_dir" -maxdepth 1 -type f -name "$gen_name" -exec cp {} "$temp_geno_dir/" \;
done
echo "Genomes copied."

######################################
run_bbsplit() {
    local file_id=$1
    local g1=$2
    local g2=$3
    local geno_dir=$4
    local reads_dir=$5
    local out_dir=$6

    # Construct file paths for the individual genomes
    local temp_g1="${temp_geno_dir}/${g1}.fasta"
    local temp_g2="${temp_geno_dir}/${g2}.fasta"

    local fasta1=$(find "$reads_dir" -maxdepth 1 -type f -name "${file_id}_S*val_1*.f*q*" -printf "%p\n" -quit)
    local fasta2=$(find "$reads_dir" -maxdepth 1 -type f -name "${file_id}_S*val_2*.f*q*" -printf "%p\n" -quit)

    if [[ ! -f $temp_g1 || ! -f $temp_g2 || -z $fasta1 || -z $fasta2 ]]; then
        echo "ERROR: Missing files for $file_id"
        return 1
    fi

    # Create a completely isolated temp folder for this specific sample
    local work_tmp="${LOCAL_TMP}/${file_id}"
    mkdir -p "$work_tmp"
    cd "$work_tmp"

    local temp_f1="${work_tmp}/$(basename "$fasta1")"
    local temp_f2="${work_tmp}/$(basename "$fasta2")"

    echo "Starting: $file_id"

    # Copy reads to local solid-state storage
    cp "$fasta1" "$temp_f1"
    cp "$fasta2" "$temp_f2"

    # Run BBSplit
    echo "Running BBSplit on $file_id..."
    bbsplit.sh -Xmx20g in1="$temp_f1" in2="$temp_f2" \
        ref_${g1}="$temp_g1" ref_${g2}="$temp_g2" \
        out_${g1}="clean_${g1}.sam" out_${g2}="clean_${g2}.sam" \
        ambig2=split nodisk=t threads=6

    # Sort output SAMs directly into compressed BAMs
    echo "Sorting output SAMs for $file_id..."
    samtools sort -@ 6 -O bam -o "sorted_${g1}.bam" "clean_${g1}.sam"
    samtools sort -@ 6 -O bam -o "sorted_${g2}.bam" "clean_${g2}.sam"

    samtools sort -@ 6 -O bam -o "ambiguous_${g1}.bam" "AMBIGUOUS_${g1}.sam"
    samtools sort -@ 6 -O bam -o "ambiguous_${g2}.bam" "AMBIGUOUS_${g2}.sam"

    # Define final scratch paths containing the mapper label
    local final_g1="${out_dir}/${file_id}_bbsplit_mappedto${g1}.sorted.bam"
    local final_g2="${out_dir}/${file_id}_bbsplit_mappedto${g2}.sorted.bam"
    local final_ambig1="${out_dir}/${file_id}_bbsplit_ambiguous_${g1}.sorted.bam"
    local final_ambig2="${out_dir}/${file_id}_bbsplit_ambiguous_${g2}.sorted.bam"

    # Safely copy back to permanent scratch
    echo "Copying $file_id results back to scratch..."
    if cp "sorted_${g1}.bam" "$final_g1" && cp "sorted_${g2}.bam" "$final_g2" && \
       cp "ambiguous_${g1}.bam" "$final_ambig1" && cp "ambiguous_${g2}.bam" "$final_ambig2"; then
        echo "Success! Cleaning up local SSD for $file_id..."
        cd /tmp
        rm -rf "$work_tmp"
    else
        echo "ERROR: Network drop while copying $file_id! Temp files kept in $work_tmp"
    fi
}
export -f run_bbsplit
#######################################

# Execute 4 parallel jobs simultaneously
parallel --jobs 4 --colsep ' ' \
    run_bbsplit {1} {2} {3} "$geno_dir" "$reads_dir" "$out_dir" :::: "$tasks_file"

# Final Master Cleanup
rm "$tasks_file"
rm -rf "$LOCAL_TMP"