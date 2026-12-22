#!/bin/bash
# Temporary version of 03a
# Organized from: raw/piwi_chip/scripts/processing_data/runSplit_Sort_sbatch_temp.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=split_hybrid
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

# ----------------------------------------------------
# 1. Global Directories & Master Temp Folders
# ----------------------------------------------------
LOCAL_TMP="/tmp/${USER}_${SLURM_JOB_ID}"
mkdir -p "$LOCAL_TMP"

temp_geno_dir="${LOCAL_TMP}/genomes"
mkdir -p "${temp_geno_dir}"

work_dir=$(readlink -f "$PWD/../../")
bam_dir=$(readlink -f ../processed/mapped)
geno_dir=$(readlink -f ../../reference/genomes)
meta_dir=$(readlink -f ../../reference/metadata)
out_dir="$bam_dir" # Writing back to the mapped directory

chip_meta="piwi_metadata_chip_flybase.tsv"
chip_meta_path="$meta_dir/$chip_meta"

# Stage the perl script locally
PERL_SCRIPT="$LOCAL_TMP/sam_jointmapsplit.pl"
cp "../../scripts/helper_scripts/sam_jointmapsplit.pl" "$PERL_SCRIPT"

# Export variables so the parallel subshells can see them
export geno_dir bam_dir out_dir temp_geno_dir LOCAL_TMP PERL_SCRIPT work_dir

# ----------------------------------------------------
# 2. Tasks File & Genome Pre-Staging
# ----------------------------------------------------
tasks_file="split_tasks.tmp"
awk -F '\t' 'NR > 1 {print $1, $8, $9}' "$chip_meta_path" > "$tasks_file"    # Chip samples
awk -F '\t' 'NR > 1 {print $2, $8, $9}' "$chip_meta_path" >> "$tasks_file"   # Input samples

echo "Pre-copying genome .fai indices to local SSD ($LOCAL_TMP)..."

# Extract columns 2 and 3 (genomes), sort to find uniques, and copy them to the node
awk '{print $2"\n"$3}' "$tasks_file" | sort | uniq | while read gen_name; do
    echo "Staging index for $gen_name..."
    find "$geno_dir" -maxdepth 1 -type f -name "${gen_name}.fasta.fai" -exec cp -n {} "$temp_geno_dir/" \;
done
echo "All required .fai files staged to SSD."

# ----------------------------------------------------
# 3. Processing Execution Function
# ----------------------------------------------------
runSplit_Sort() {
    set -e

    local sample_id=$1
    local genome1=$2
    local genome2=$3

    # Locate the SAM or BAM on the permanent drive
    shopt -s nullglob
    local aln_matches=("${bam_dir}/${sample_id}_"*"${genome1}_${genome2}_hybrid_genome".{sam,bam,sorted.bam})
    shopt -u nullglob

    if [[ ${#aln_matches[@]} -eq 0 ]]; then
        echo "ERROR: Alignment file not found for sample ID: $sample_id" >&2
        return 1
    fi

    local input_aln="${aln_matches[0]}"
    local file_name=$(basename "$input_aln")
    local base_name="${file_name%.*}"
    local final_prefix="${out_dir}/${file_name//_mapped*/}"

    # Target the staged local .fai files
    local local_fai1="${temp_geno_dir}/${genome1}.fasta.fai"
    local local_fai2="${temp_geno_dir}/${genome2}.fasta.fai"

    # Define final output paths
    local final_bam1="${final_prefix}_mappedto${genome1}.sorted.bam"
    local final_bam2="${final_prefix}_mappedto${genome2}.sorted.bam"

    # Skip check: if both sorted BAMs already exist and aren't empty, skip
    if [[ -s "$final_bam1" && -s "$final_bam2" ]]; then
        echo "SKIPPING $sample_id: Sorted BAM files already exist."
        return 0
    fi

    # Create a completely isolated temp folder for this specific sample on the SSD
    local work_tmp="${LOCAL_TMP}/${sample_id}"
    mkdir -p "$work_tmp"
    cd "$work_tmp"

    local perl_input="$input_aln"

    echo "Starting: $sample_id"

    # If it is a BAM, decompress directly to the local SSD
    if [[ "$input_aln" == *.bam ]]; then
        echo "  Detected BAM. Decompressing to SSD for Perl script..."
        perl_input="${work_tmp}/${base_name}.sam"
        samtools view -h "$input_aln" > "$perl_input"
    fi

    echo "  Running sam_jointmapsplit.pl..."
    perl "$PERL_SCRIPT" "$local_fai1" "$local_fai2" "$perl_input"

    local local_bam1_tmp="${work_tmp}/out1.bam"
    local local_bam2_tmp="${work_tmp}/out2.bam"

    # Sort and compress directly on the SSD
    echo "  Sorting outputs into compressed BAMs..."
    samtools view -Suh "${base_name}.split1.sam" | samtools sort -T "${work_tmp}/temp1" -O bam -@ 12 -o "$local_bam1_tmp" -
    samtools view -Suh "${base_name}.split2.sam" | samtools sort -T "${work_tmp}/temp2" -O bam -@ 12 -o "$local_bam2_tmp" -

    # Safely copy the clean sorted BAMs back to permanent scratch
    echo "  Copying $sample_id sorted BAMs back to scratch..."
    if cp "$local_bam1_tmp" "$final_bam1" && cp "$local_bam2_tmp" "$final_bam2"; then
        echo "Success! Cleaning up local SSD for $sample_id..."
        cd /tmp
        rm -rf "$work_tmp"
    else
        echo "ERROR: Network drop while copying $sample_id! Temp files kept in $work_tmp"
    fi
}
export -f runSplit_Sort

# ----------------------------------------------------
# 4. Execution & Final Master Cleanup
# ----------------------------------------------------
# Using --line-buffer ensures echo statements don't get jumbled across jobs
parallel --line-buffer --jobs 4 --colsep ' ' \
    runSplit_Sort {1} {2} {3} :::: "$tasks_file"

# Cleanup the master temporary files
rm "$tasks_file"
rm -rf "$LOCAL_TMP"
echo "All tasks completed and node cleaned."