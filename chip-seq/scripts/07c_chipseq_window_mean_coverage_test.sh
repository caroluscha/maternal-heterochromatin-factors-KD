#!/bin/bash
# Test version of 07b (1bp coverage to bigWig)
# Organized from: raw/piwi_chip/scripts/processing_data/runCoverageMean_test_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=cov
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

export LOCAL_TMP="/tmp/${USER}_${SLURM_JOB_ID}"
mkdir -p "$LOCAL_TMP"

# Cleanup overarching temp folder on exit
trap 'rm -rf "$LOCAL_TMP"; echo "Cleaned up overarching $LOCAL_TMP"' EXIT

# Directories & Tools
export bedGraphToBigWig="bedGraphToBigWig"
work_dir=$(readlink -f "$PWD/../../")
bam_dir=$(readlink -f ../processed/mapped)
geno_dir=$(readlink -f ../../reference/genomes)
meta_dir=$(readlink -f ../../reference/metadata)

chip_meta="piwi_metadata_chip_flybase.tsv"
chip_meta_path="$meta_dir/$chip_meta"

# Get all BAMs
readarray -t sorted_bam < <(find "$bam_dir" -type f -name "*_mappedtodmel-all-chromosome-r6.61.sorted.bam" ! -name ".bai" -printf "%f\n")

# ---------------------------------------------------------
# 1. PRE-COPY TARGETED GENOME FILES (Runs once)
# ---------------------------------------------------------
readarray -t genomes < <(awk -F '\t' 'NR > 1 {print $8}' "$chip_meta_path" | sort -u)
echo "Pre-copying targeted genome reference files to local SSD..."

win_sizes=("100kb" "20kb" "1kb" "1bp")

for genome in "${genomes[@]}"; do
    fai_file="${geno_dir}/${genome}.fasta.fai"
    [[ -f "$fai_file" ]] && cp "$fai_file" "$LOCAL_TMP/" || { echo "ERROR: Missing $fai_file" >&2; exit 1; }

    for win in "${win_sizes[@]}"; do
        bed_file="${geno_dir}/${genome}.fasta.${win}.bed"
        [[ -f "$bed_file" ]] && cp "$bed_file" "$LOCAL_TMP/" || { echo "ERROR: Missing $bed_file" >&2; exit 1; }
    done
done
echo "Successfully cached all reference files."
echo ""

# ---------------------------------------------------------
# 2. THE BAM PROCESSING FUNCTION
# ---------------------------------------------------------
process_bam () {
    local bam_in="$1"
    local bam_dir="$2"
    local work_dir="$3"

    # Parse genome name natively to locate the shared reference files
    local win1="${bam_in/*mappedto/}"
    local genome_name="${win1/.sorted.bam/}"

    # Setup isolated task directory
    local task_tmp="${LOCAL_TMP}/${bam_in}"
    mkdir -p "$task_tmp"

    local tmp_inBam="${task_tmp}/${bam_in}"
    local tmp_fai="${LOCAL_TMP}/${genome_name}.fasta.fai"

    echo "Copying BAM to node: $bam_in"
    cp "${bam_dir}/${bam_in}" "$tmp_inBam"

    # Define array locally inside the subshell
    local sizes=("100kb" "20kb" "1kb" "1bp")

    # Loop through all window sizes using the single copied BAM
    for win_size in "${sizes[@]}"; do
        echo "  -> Processing $win_size for $bam_in"

        local tmp_windows="${LOCAL_TMP}/${genome_name}.fasta.${win_size}.bed"
        local out_dir="${work_dir}/counts/${win_size}"
        mkdir -p "$out_dir"

        local tmp_sortedBed="${task_tmp}/${bam_in//.sorted.bam/}_${win_size}_sorted_meancov.bed"
        local final_sortedBed="${out_dir}/${bam_in//.sorted.bam/}_${win_size}_sorted_meancov.bed"

        # -S 4G keeps memory footprint strict, allowing us to run multiple BAMs at once
        bedtools coverage -g "$tmp_fai" -a "$tmp_windows" -b "$tmp_inBam" -mean -sorted | \
            sort -S 16G -T "$task_tmp" -k1,1 -k2,2n > "$tmp_sortedBed"

        if [[ "$win_size" == "1bp" ]]; then
            local tmp_outBw="${task_tmp}/${bam_in//.sorted.bam/}_${win_size}_meancov.bw"
            local final_outBw="${out_dir}/${bam_in//.sorted.bam/}_${win_size}_meancov.bw"

            "$bedGraphToBigWig" "$tmp_sortedBed" "$tmp_fai" "$tmp_outBw"
            cp "$tmp_outBw" "$final_outBw"
        else
            cp "$tmp_sortedBed" "$final_sortedBed"
        fi
    done

    # Clean up the 10GB BAM file and all temp outputs to prep the node for the next BAM
    rm -rf "$task_tmp"
    echo "Finished all windows for: $bam_in"
}
export -f process_bam

# ---------------------------------------------------------
# 3. EXECUTE GNU PARALLEL OVER THE BAM FILES
# ---------------------------------------------------------

# By passing the variables as arguments ({}), we don't have to worry about export failures.
# We can comfortably run 4 BAMs at a time. (4 jobs * 4G sort limit = 16GB total RAM usage)
parallel --line-buffer -j 4 --halt soon,fail=1 process_bam {} "$bam_dir" "$work_dir" ::: "${sorted_bam[@]}"