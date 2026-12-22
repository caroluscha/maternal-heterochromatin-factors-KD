#!/bin/bash
# Map reads to the TE consensus (masked genome + TE consensus hybrid), single-end
# Organized from: raw/piwi_chip/scripts/processing_data/runMapping_bwa_SE_TEcon_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=map_bwa_hybrid
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories & Master Temp Folders
# ----------------------------------------------------
# Setup local SSD staging directories for Savio
LOCAL_TMP="/tmp/${USER}_${SLURM_JOB_ID}"
mkdir -p "$LOCAL_TMP"

temp_geno_dir="${LOCAL_TMP}/genomes"
mkdir -p "${temp_geno_dir}"

reads_dir=$(readlink -f ../data/raw_reads/)
geno_dir=$(readlink -f ../../reference/genomes)
mkdir -p "../processed/mapped"
out_dir=$(readlink -f "../processed/mapped")
meta_dir=$(readlink -f ../../reference/metadata)

chip_meta=piwi_metadata_chip_TE_con_set.tsv
chip_meta_path="$meta_dir/$chip_meta"

# Export variables so the parallel subshells can see them
export geno_dir reads_dir out_dir temp_geno_dir LOCAL_TMP

# ----------------------------------------------------
# 2. Tasks File & Genome Pre-Staging
# ----------------------------------------------------
tasks_file="bwa_tasks.tmp"
awk -F '\t' 'NR > 1 {print $1, $8, $9}' "$chip_meta_path" > "$tasks_file"    # Chip samples
awk -F '\t' 'NR > 1 {print $2, $8, $9}' "$chip_meta_path" >> "$tasks_file"   # Input samples

echo "Pre-copying genome fasta files to local SSD ($LOCAL_TMP)..."

# Construct and copy the hybrid genome file
awk '{print $2"_"$3"_hybrid_genome.fasta"}' "$tasks_file" | sort | uniq | while read gen_name; do
    echo "Copying $gen_name..."
    find "$geno_dir" -maxdepth 1 -type f -name "$gen_name" -exec cp {} "$temp_geno_dir/" \;

    # Build a fresh, clean BWA index right on the SSD for the hybrid genome
    echo "Building BWA index for $gen_name. This will take a minute..."
    bwa index "${temp_geno_dir}/${gen_name}"
done
echo "Genomes copied and indexed."

# ----------------------------------------------------
# 3. Mapping & Sorting Execution Function
# ----------------------------------------------------
run_mapping() {
    set -e

    local file_id=$1
    local g1=$2
    local g2=$3
    local geno_dir=$4
    local reads_dir=$5
    local out_dir=$6

    # Target the hybrid genome
    local genome_name="${g1}_${g2}_hybrid_genome.fasta"
    local temp_genome="${temp_geno_dir}/${genome_name}"

    # Locate Read 1 and Read 2 on the permanent drive
    local fasta1=$(find "$reads_dir" -maxdepth 1 -type f -name "${file_id}_S*val_1*.f*q*" -printf "%p\n" -quit)
    #local fasta1=$(find "$reads_dir" -maxdepth 1 -type f -name "${file_id}_S*_trimmed.fq.gz" -printf "%p\n" -quit)
    local fasta2=$(find "$reads_dir" -maxdepth 1 -type f -name "${file_id}_S*val_2*.f*q*" -printf "%p\n" -quit)

    # Check that the local genome and both read files exist
    if [[ ! -f "$temp_genome" || -z "$fasta1" || -z "$fasta2" ]]; then
        echo "ERROR: Missing files for $file_id"
        return 1
    fi

    # Define final output path as a sorted BAM
    local final_out_bam="${out_dir}/${file_id}_mappedto${genome_name/.fasta/}.sorted.bam"

    # Skip check: if the sorted BAM already exists and isn't empty, skip the mapping
    if [[ -s "$final_out_bam" ]]; then
        echo "SKIPPING $file_id: Sorted BAM file already exists."
        return 0
    fi

    # Create a completely isolated temp folder for this specific sample on the SSD
    local work_tmp="${LOCAL_TMP}/${file_id}"
    mkdir -p "$work_tmp"
    cd "$work_tmp"

    local temp_f1="${work_tmp}/$(basename "$fasta1")"
    local temp_f2="${work_tmp}/$(basename "$fasta2")"
    local temp_se="${work_tmp}/${file_id}_combined_SE.fq.gz"
    local local_sam="${work_tmp}/local_mapped.sam"
    local local_bam="${work_tmp}/local_sorted.bam"

    echo "Starting: $file_id"

    # Copy reads to local solid-state storage to prevent network bottlenecks
    echo "Copying reads to SSD for $file_id..."
    cp "$fasta1" "$temp_f1"
    cp "$fasta2" "$temp_f2"

    echo "Combining R1 and R2 for single-end mapping for $file_id..."
    cat "$temp_f1" "$temp_f2" > "$temp_se"

    # Run BWA directly on the SSD using standard paired-end inputs (no -p flag)
    echo "Running BWA on $file_id..."

    #bwa mem -t 6 "$temp_genome" "$temp_f1" "$temp_f2" > "$local_sam"
    bwa mem -t 6 "$temp_genome" "$temp_f1" "$temp_f2" > "$local_sam"
    # Sort the raw SAM file into a compressed BAM directly on local storage
    echo "Sorting SAM into compressed BAM for $file_id..."
    samtools sort -@ 6 -O bam -o "$local_bam" "$local_sam"

    # Remove the large local SAM file to keep the local SSD clear
    rm -f "$local_sam"

    # Safely copy the clean sorted BAM back to permanent scratch
    echo "Copying $file_id sorted BAM back to scratch..."
    if cp "$local_bam" "$final_out_bam"; then
        echo "Success! Cleaning up local SSD for $file_id..."
        cd /tmp
        rm -rf "$work_tmp"
    else
        echo "ERROR: Network drop while copying $file_id! Temp files kept in $work_tmp"
    fi
}
export -f run_mapping
# ----------------------------------------------------

# Execute 4 parallel jobs simultaneously
parallel --line-buffer --jobs 4 --colsep ' ' \
    run_mapping {1} {2} {3} "$geno_dir" "$reads_dir" "$out_dir" :::: "$tasks_file"

# Final Master Cleanup
rm "$tasks_file"
rm -rf "$LOCAL_TMP"