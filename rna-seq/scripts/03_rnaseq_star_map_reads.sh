#!/bin/bash
# Map reads with STAR
# Organized from: raw/piwi_RNA/scripts/processing_data/runMapping_RNA_STAR_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
# Job name:
#SBATCH --job-name=map
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

set -euo pipefail

#sbatch script to map reads. needs run_mapping_RNA_STAR.sh
# ---- merged from helper script run_mapping_RNA_STAR.sh ----
# general use for mapping RNA seq reads. generates a bam file.

set -euo pipefail

runMapping_RNA_STAR () {
    ### SET UP THE SAMPLES AND GENOMES FOR MAPPING
    ## Input is in the format FASTQ1#FASTQ2#PREFIX#GENOMEFILE#WORKINGDIRECTORY#GENOMEDIRECTORY
    input=$1
    fastq1=$( echo $1 | cut -f 1 -d \# ) #first paired end read
    fastq2=$( echo $1 | cut -f 2 -d \# ) #second paired end read
    prefix=$( echo $1 | cut -f 3 -d \# ) #prefix for the output bam file
    genome=$( echo $1 | cut -f 4 -d \# ) #mapping read to this genome file
    work_dir=$( echo $1 | cut -f 5 -d \# ) #working directory
    geno_dir=$( echo $1 | cut -f 6 -d \# ) #genome directory
    mode=$( echo $1 | cut -f 7 -d \# )

    read1=${work_dir}/reads/${fastq1}
    read2=${work_dir}/reads/${fastq2}
    geno_path="${geno_dir}/${genome}"
    star_index="${geno_path}_star_index"
    out_dir="${work_dir}/mapped"
    mkdir -p "$out_dir"
    out_prefix="${out_dir}/${prefix}_mappedto${genome%.*}_"

    threads="${SLURM_CPUS_PER_TASK:-4}"
    if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
    # convert MB → bytes
      sort_ram=$(( SLURM_MEM_PER_NODE * 1000 * 1000 * 90 / 100 ))
      echo "$SLURM_MEM_PER_NODE"
    elif [[ -n "${SLURM_MEM_PER_CPU:-}" ]]; then
    # per core, so multiply by threads
      sort_ram=$(( SLURM_MEM_PER_CPU * threads * 1000 * 1000 * 90 / 100))
    else
    # fallback if no SLURM mem variables set (e.g. running locally)
      sort_ram=$(( 8 * 1000 * 1000 * 1000 ))   # 8 GB default
    fi

	## DOUBLE-CHECK EVERYTHING IS ALL READY TO GO
    # ---- logging / sanity ----
    echo "Input string     : $input"
    echo "Mode             : $mode"
    echo "R1               : $read1"
    echo "R2               : $read2"
    echo "Genome file      : $genome"
    echo "STAR index dir   : $star_index"
    echo "Output prefix    : $out_prefix"
    echo "Threads          : $threads"
    [[ -r "$read1" && -r "$read2" ]] || { echo "ERROR: FASTQs not found"; return 3; }
    [[ -d "$star_index" ]] || { echo "ERROR: STAR index dir not found: $star_index"; return 4; }
    # Decompressor (works for .gz or plain fastq)
    if [[ "$read1" == *.gz ]]; then
      if command -v pigz >/dev/null 2>&1; then READCMD="pigz -dc"; else READCMD="zcat"; fi
    else
      READCMD="cat"
    fi

    COMMON_FLAGS=(
      --genomeDir "$star_index"
      --readFilesIn "$read1" "$read2"
      --readFilesCommand "$READCMD"
      --runThreadN "$threads"
      --outSAMtype BAM SortedByCoordinate
      --outSAMattributes NH HI AS nM XS
      --limitBAMsortRAM "$sort_ram"
      --outFileNamePrefix "$out_prefix"
      --outSAMunmapped Within KeepPairs
      --outFilterMultimapNmax 300
    )

  case "$mode" in
      genome)
        # Spliced RNA-seq mapping (index must be built with GTF; no need to pass GTF here)
        STAR "${COMMON_FLAGS[@]}" \
             --twopassMode Basic \
        ;;
      te)
        # TE consensus mapping (DNA-like; no splicing)
        STAR "${COMMON_FLAGS[@]}" \
             --alignIntronMax 1 \
             --alignSJoverhangMin 999 \
             --alignEndsType EndToEnd \
             --outFilterScoreMinOverLread 0.3 \
             --outFilterMatchNminOverLread 0.3
        ;;
      *)
        echo "ERROR: Unknown MODE '$mode'. Use 'genome' or 'te'." >&2
        return 2
        ;;
    esac

}
export -f runMapping_RNA_STAR
# ---- end of run_mapping_RNA_STAR.sh ----
work_dir=$(readlink -f "$PWD/../../")
reads_dir=$(readlink -f ../data/raw_reads)
files_dir=$(readlink -f ../../reference/)

meta_dir=$(readlink -f ../../reference/metadata)
meta_tsv="piwi_metadata_RNA_TEcon.tsv"
meta_path="$meta_dir/$meta_tsv"

readarray -t sample_ids < <(awk -F '\t' 'NR > 1 {print $1}' "$meta_path")
readarray -t genomes < <(awk -F '\t' 'NR > 1 {print $6}' "$meta_path")

inpt_all=()
for i in "${!sample_ids[@]}"
do
    sample_id="${sample_ids[$i]}"
    fasta1=$(find "$reads_dir" -maxdepth 1 -type f -name "${sample_id}*val_1.fq.gz" -printf "%f\n" -quit)
    fasta2=$(find "$reads_dir" -maxdepth 1 -type f -name "${sample_id}*val_2.fq.gz" -printf "%f\n" -quit)

    genome_path=$(find "$files_dir" -type f -name "${genomes[$i]}.fasta" -print -quit)
    genome=$(basename "$genome_path")
    geno_dir=$(dirname "$genome_path")

    if [[ -z "${fasta1:-}" || -z "${fasta2:-}" ]]; then
        echo "WARN: FASTQs missing for $sample_id — skipping."
        continue
    fi
    if [[ -z "${genome_path:-}" ]]; then
        echo "WARN: genome ${genomes[$i]}.fasta not found — skipping $sample_id."
        continue
    fi

    prefix="$sample_id"
    mode="genome"
    inpt="${fasta1}#${fasta2}#${prefix}#${genome}#${work_dir}#${geno_dir}#${mode}"

    echo ""
    echo "sample : $sample_id"
    echo "genome : $genome"
    echo "inpt   : $inpt"
    echo "fasta1 : $fasta1"
    echo "fasta2 : $fasta2"
    inpt_all+=("$inpt")
    runMapping_RNA_STAR "$inpt"
done

#parallel -j 4 runMapping_RNA_STAR ::: ${inpt_all[@]}

