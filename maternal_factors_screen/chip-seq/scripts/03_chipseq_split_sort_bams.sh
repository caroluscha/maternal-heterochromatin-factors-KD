#!/bin/bash
# Split hybrid alignments into D. melanogaster and spike-in reads (sam_jointmapsplit.pl), sort, index
# Organized from: raw/piwi_chip/scripts/processing_data/runSplit_Sort_sbatch.sh
# STATUS: reviewed (Dec 29, 2026)
# Job name:
#SBATCH --job-name=split
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

#SBATCH --job-name=split
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --ntasks=24
#SBATCH --time=100:00:00

set -euo pipefail

# Make Master Temp Folder
LOCAL_TMP="/tmp/${USER}_${SLURM_JOB_ID}"
mkdir -p "$LOCAL_TMP"

# Directories
work_dir=$(readlink -f ../processed)
bam_dir=$(readlink -f ../processed/genome_alignments)
geno_dir=$(readlink -f ../../../reference/genomes)
meta_dir=$(readlink -f ../../../reference/metadata)
scripts_dir=$(readlink -f ../../../helper_scripts)

chip_meta=piwi_metadata_chip_flybase.tsv
chip_meta_path="$meta_dir/$chip_meta"

readarray -t chip_files < <(awk -F '\t' 'NR > 1 {print $1}' "$chip_meta_path")
readarray -t input_files < <(awk -F '\t' 'NR > 1 {print $2}' "$chip_meta_path")
files=("${chip_files[@]}" "${input_files[@]}")
readarray -t genome1 < <(awk -F '\t' 'NR > 1 {print $8}' "$chip_meta_path")
genome1=("${genome1[@]}" "${genome1[@]}")
readarray -t genome2 < <(awk -F '\t' 'NR > 1 {print $9}' "$chip_meta_path")
genome2=("${genome2[@]}" "${genome2[@]}")

export bam_dir geno_dir scripts_dir LOCAL_TMP

# Build array with full file paths using %p
inpt_all=()
for i in "${!files[@]}"
do
    fai1=$(find "$geno_dir" -maxdepth 1 -type f -name "${genome1[$i]}.fasta.fai" -printf "%p\n" -quit)
    fai2=$(find "$geno_dir" -maxdepth 1 -type f -name "${genome2[$i]}.fasta.fai" -printf "%p\n" -quit)
    hyb_bam=$(find "$bam_dir" -maxdepth 1 -type f -name "${files[$i]}_*${genome1[$i]}_${genome2[$i]}_hybrid_genome.sorted.bam" -printf "%p\n" -quit)  # from 02

    for check in fai1 fai2 hyb_bam; do
        if [[ -z "${!check}" ]]; then
            echo "ERROR: $check not found for sample '${files[$i]}' (genome1=${genome1[$i]}, genome2=${genome2[$i]})" >&2
            exit 1
        fi
    done

    # Pack variables separated by a #
    inpt="${hyb_bam}#${fai1}#${fai2}"
    inpt_all+=("$inpt")
done

######################################
run_split_sort() {
    # Unpack the inputs
    local hyb_bam=$(echo $1 | cut -f 1 -d \#)
    local fai1_path=$(echo $1 | cut -f 2 -d \#)
    local fai2_path=$(echo $1 | cut -f 3 -d \#)

    # Extract basenames and prefixes
    local bam_base=$(basename "$hyb_bam")
    local sam_base="${bam_base%.sorted.bam}.sam"   # sam_jointmapsplit.pl reads SAM
    local fai1_base=$(basename "$fai1_path")
    local fai2_base=$(basename "$fai2_path")

    local species1=${fai1_base//.fa*.fai/}
    local species2=${fai2_base//.fa*.fai/}
    local prefix=${sam_base//_mapped*/}

    # Output destinations on permanent scratch
    local outBam1="${bam_dir}/${prefix}_mappedto${species1}.sorted.bam"
    local outBam2="${bam_dir}/${prefix}_mappedto${species2}.sorted.bam"

    echo "Starting processing for $prefix..."

    # Create a completely isolated temp folder for this specific sample
    local work_tmp="${LOCAL_TMP}/${prefix}"
    mkdir -p "$work_tmp"

    # CD into the temp drive so the Perl script drops files here
    cd "$work_tmp"

    # Copy the genome indices to the local SSD and convert the hybrid BAM to SAM there
    echo "Converting $prefix BAM to SAM on local node storage..."
    cp "$fai1_path" "$fai2_path" ./
    samtools view -h -@ 6 "$hyb_bam" > "$sam_base"
    # Run Perl split script locally
    echo "Splitting $prefix..."
    perl "$scripts_dir/sam_jointmapsplit.pl" "$fai1_base" "$fai2_base" "$sam_base"

    # Expected output names from the Perl script
    local split1sam="${sam_base//.sam/}.split1.sam"
    local split2sam="${sam_base//.sam/}.split2.sam"

    # Sort BAMs and save them temporarily in the local SSD.
    # Notice we pass -T prefix to force samtools temp chunks onto the SSD too.
    echo "Sorting into BAMs for $prefix..."
    samtools view -Suh "$split1sam" | samtools sort -T "${prefix}_1_tmp" -O bam -@ 6 -o "local_1.bam" -
    samtools view -Suh "$split2sam" | samtools sort -T "${prefix}_2_tmp" -O bam -@ 6 -o "local_2.bam" -
    # Index both BAMs on the SSD
    samtools index "local_1.bam"
    samtools index "local_2.bam"

    # Safely copy back to the global scratch drive
    if cp "local_1.bam" "$outBam1" && cp "local_1.bam.bai" "${outBam1}.bai" \
        && cp "local_2.bam" "$outBam2" && cp "local_2.bam.bai" "${outBam2}.bai"; then
        echo "Successfully copied $prefix BAMs to scratch. Cleaning up..."

        # Delete local node temp files
        cd /tmp
        rm -rf "$work_tmp"
    else
        echo "ERROR: Network drop while copying $prefix back! Files kept in $work_tmp"
    fi
}
export -f run_split_sort
#######################################

# Run the array using parallel
parallel -j 4 --line-buffer --halt soon,fail=1 run_split_sort ::: "${inpt_all[@]}"

# Final master node cleanup
rm -rf "$LOCAL_TMP"
