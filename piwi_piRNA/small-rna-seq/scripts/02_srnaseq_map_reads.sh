#!/bin/bash
# Map small RNA reads (bowtie)
# Organized from: raw/piwi_small_RNA/scripts/processing_data/runMapping_sRNA_sbatch.sh
# STATUS: reviewed (Dec 30, 2026)
# Job name:
#SBATCH --job-name=map_sRNA
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=24
#SBATCH --time=100:00:00

# Run from piwi_piRNA/small-rna-seq/scripts/
# bowtie -v 1 -k 1 --best, single end; each mapping passes its unmapped reads on (--un):
#   1. trimmed reads -> miRNA library   -> unmapped: <lib>_miRNAfiltered.fq
#   2. miRNA-filtered -> ncRNA library  -> unmapped: <lib>_ncRNAfiltered.fq
#   3. ncRNA-filtered -> TE consensus   -> unmapped: <lib>_TEconfiltered.fq
#   4. ncRNA-filtered -> D. mel genome  -> unmapped: <lib>_unmapped.fq
# References from the small RNA sheet (columns 5-8)
# Input:  ../processed/trimmed_reads/<lib>*trimmed.fq.gz (01)
# Output: ../processed/genome_alignments/<prefix>_mappedto<reference>.sorted.bam (-> 04); filtered .fq in ../processed/trimmed_reads/

set -euo pipefail
# ---- merged from helper script run_mapping_sRNA.sh (single-end reads) ----

runMapping_sRNA () {

    input=$1
    fastq1=$( echo $1 | cut -f 1 -d \# ) #single end read
    prefix=$( echo $1 | cut -f 2 -d \# ) #prefix for the output bam file
    genome=$( echo $1 | cut -f 3 -d \# ) #mapping read to this genome file
    work_dir=$( echo $1 | cut -f 4 -d \# ) #working directory
    geno_dir=$( echo $1 | cut -f 5 -d \# ) #genome directory
    unmapped_reads=$( echo $1 | cut -f 6 -d \# ) #file name of unmapped reads

    reads_dir="$work_dir/trimmed_reads"   # trimmed reads (01) and the filtered .fq written here
    mapped_dir="$work_dir/genome_alignments"
    mkdir -p "$reads_dir" "$mapped_dir"

    read1="$reads_dir/${fastq1}"
    unmapped_path="$reads_dir/$unmapped_reads"

    geno_path="${geno_dir}/${genome}"
    out_bam="$mapped_dir/${prefix}_mappedto${genome%.fa*}.sorted.bam"
    temp_prefix="$mapped_dir/${prefix}_mappedto${genome%.fa*}_tmp"

    threads="${SLURM_CPUS_PER_TASK:-4}"

    [[ -s "$read1" ]] || { echo "ERROR: read file not found or empty: $read1" >&2; exit 1; }

    if [[ ! -s "${geno_path}.1.ebwt" && ! -s "${geno_path}.1.ebwtl" ]]; then
        echo "ERROR: bowtie index not found: $geno_path" >&2
        exit 1
    fi

    command -v bowtie >/dev/null 2>&1 || { echo "ERROR: bowtie not found in PATH" >&2; exit 1; }
    command -v samtools >/dev/null 2>&1 || { echo "ERROR: samtools not found in PATH" >&2; exit 1; }

    [[ -w "$mapped_dir" ]] || { echo "ERROR: cannot write to $mapped_dir" >&2; exit 1; }

	 ## DOUBLE-CHECK EVERYTHING IS ALL READY TO GO
    echo "Full input string:   $input"
    echo "Read file (fastq1):  $fastq1"
    echo "Prefix:              $prefix"
    echo "Genome index:        $genome"
    echo "Work dir:            $work_dir"
    echo "Genome dir:          $geno_dir"
    echo "Reads dir:           $reads_dir"
    echo "Mapped dir:          $mapped_dir"
    echo "Read1 full path:     $read1"
    echo "Unmapped output:     $unmapped_path"
    echo "Genome index path:   $geno_path"
    echo "Sorted BAM output:   $out_bam"
    echo "Temp prefix:         $temp_prefix"
    echo "Threads:             $threads"

    bowtie -v 1 -k 1 --best -p "$threads" --un "$unmapped_path" -x "$geno_path" "$read1" -S \
    | samtools sort -@ $threads -T $temp_prefix -o "$out_bam"

}
export -f runMapping_sRNA
# ---- end of run_mapping_sRNA.sh ----
files_dir=$(readlink -f ../../../reference)
work_dir=$(readlink -f ../processed)
reads_dir=$(readlink -f "../processed/trimmed_reads")  # trimmed reads from 01

meta_dir=$(readlink -f ../../../reference/metadata)
meta_tsv=piwi_metadata_small_RNA.tsv
meta_path="$meta_dir/$meta_tsv"

readarray -t sample_ids < <(awk -F '\t' 'NR > 1 {print $1}' "$meta_path")
readarray -t mirna_libs < <(awk -F '\t' 'NR > 1 {print $6}' "$meta_path")
readarray -t ncrna_libs < <(awk -F '\t' 'NR > 1 {print $7}' "$meta_path")
readarray -t tecon_libs < <(awk -F '\t' 'NR > 1 {print $8}' "$meta_path")
readarray -t genomes < <(awk -F '\t' 'NR > 1 {print $5}' "$meta_path")

for i in ${!sample_ids[@]}
do

    sample_id=${sample_ids[$i]}
    fastq1=$(find "$reads_dir" -maxdepth 1 -type f -name "${sample_id}*trimmed.fq.gz" -printf "%f\n" -quit)

    readarray -t mirna_path < <(find "$files_dir" -type f -name "${mirna_libs[$i]}" -print)
    mirna_dir=$(dirname "${mirna_path[0]}")
    mirna_lib=$(basename "${mirna_path[0]}")
    mirna_filtered_read=${sample_id}_miRNAfiltered.fq
    inpt1=${fastq1}#${sample_id}#${mirna_lib}#${work_dir}#${mirna_dir}#${mirna_filtered_read}

    readarray -t ncrna_path < <(find "$files_dir" -type f -name "${ncrna_libs[$i]}" -print)
    ncrna_dir=$(dirname "${ncrna_path[0]}")
    ncrna_lib=$(basename "${ncrna_path[0]}")
    ncrna_prefix=${mirna_filtered_read%.*}
    ncrna_filtered_read=${sample_id}_ncRNAfiltered.fq
    inpt2=${mirna_filtered_read}#${ncrna_prefix}#${ncrna_lib}#${work_dir}#${ncrna_dir}#${ncrna_filtered_read}

    readarray -t tecon_path < <(find "$files_dir" -type f -name "${tecon_libs[$i]}" -print)
    tecon_dir=$(dirname "${tecon_path[0]}")
    tecon_lib=$(basename "${tecon_path[0]}")
    tecon_prefix=${ncrna_filtered_read%.*}
    tecon_filtered_read=${sample_id}_TEconfiltered.fq
    inpt3=${ncrna_filtered_read}#${tecon_prefix}#${tecon_lib}#${work_dir}#${tecon_dir}#${tecon_filtered_read}

    readarray -t geno_path < <(find "$files_dir" -type f -name "${genomes[$i]}" -print)
    geno_dir=$(dirname "${geno_path[0]}")
    genome=$(basename "${geno_path[0]}")
    prefix=${ncrna_filtered_read%.*}
    unmapped=${sample_id}_unmapped.fq
    inpt4=${ncrna_filtered_read}#${prefix}#${genome}#${work_dir}#${geno_dir}#${unmapped}

    # ==== Error checks for the FASTQ ====

    if [[ -z "$fastq1" ]]; then
        echo "ERROR: no FASTQ file found for sample $sample_id" >&2
        exit 1
    elif [[ ! -s "$reads_dir/$fastq1" ]]; then
        echo "ERROR: FASTQ file not found or empty: $reads_dir/$fastq1" >&2
        exit 1
    fi

    # miRNA
    if [[ ${#mirna_path[@]} -eq 0 ]]; then
        echo "ERROR: no miRNA lib found for ${mirna_libs[$i]}" >&2
        exit 1
    elif [[ ${#mirna_path[@]} -gt 1 ]]; then
        echo "ERROR: multiple miRNA libs found for ${mirna_libs[$i]}:" >&2
        printf '  %s\n' "${mirna_path[@]}" >&2
        exit 1
    fi

    # ==== Error checks for reference paths ====
    # ncRNA
    if [[ ${#ncrna_path[@]} -eq 0 ]]; then
        echo "ERROR: no ncRNA lib found for ${ncrna_libs[$i]}" >&2
        exit 1
    elif [[ ${#ncrna_path[@]} -gt 1 ]]; then
        echo "ERROR: multiple ncRNA libs found for ${ncrna_libs[$i]}:" >&2
        printf '  %s\n' "${ncrna_path[@]}" >&2
        exit 1
    fi

    # TE consensus
    if [[ ${#tecon_path[@]} -eq 0 ]]; then
        echo "ERROR: no TE consensus lib found for ${tecon_libs[$i]}" >&2
        exit 1
    elif [[ ${#tecon_path[@]} -gt 1 ]]; then
        echo "ERROR: multiple TE consensus libs found for ${tecon_libs[$i]}:" >&2
        printf '  %s\n' "${tecon_path[@]}" >&2
        exit 1
    fi

    # Genome
    if [[ ${#geno_path[@]} -eq 0 ]]; then
        echo "ERROR: no genome fasta found for ${genomes[$i]}.fasta" >&2
        exit 1
    elif [[ ${#geno_path[@]} -gt 1 ]]; then
        echo "ERROR: multiple genome fastas found for ${genomes[$i]}:" >&2
        printf '  %s\n' "${geno_path[@]}" >&2
        exit 1
    fi

    echo "================ Sample $i ================="
    echo "Sample ID:           $sample_id"
    echo "Input FASTQ:         $fastq1"
    echo ""
    echo "miRNA lib:           ${mirna_libs[$i]}"
    echo "miRNA path:          $mirna_path"
    echo "miRNA dir:           $mirna_dir"
    echo "miRNA filtered out:  $mirna_filtered_read"
    echo "inpt1:               $inpt1"
    echo ""
    echo "ncRNA lib:           ${ncrna_libs[$i]}"
    echo "ncRNA path:          $ncrna_path"
    echo "ncRNA dir:           $ncrna_dir"
    echo "ncRNA filtered out:  $ncrna_filtered_read"
    echo "inpt2:               $inpt2"
    echo ""
    echo "TEcons lib:          ${tecon_libs[$i]}"
    echo "TEcons path:         $tecon_path"
    echo "TEcons dir:          $tecon_dir"
    echo "TEcons filtered out: $tecon_filtered_read"
    echo "inpt3:               $inpt3"
    echo ""
    echo "Genome basename:     ${genomes[$i]}"
    echo "Genome fasta path:   $geno_path"
    echo "Genome dir:          $geno_dir"
    echo "Genome filtered out: $unmapped"
    echo "inpt4:               $inpt4"
    echo "==========================================="
    echo ""

    runMapping_sRNA "$inpt1"

    # BEFORE run 2 (ncRNA) – require miRNA-filtered FASTQ
    if [[ ! -s "$reads_dir/$mirna_filtered_read" ]]; then
        echo "ERROR: miRNA-filtered FASTQ not created or empty: $reads_dir/$mirna_filtered_read (sample $sample_id)" >&2
        exit 1
    fi

    runMapping_sRNA "$inpt2"

    # BEFORE run 3 (TE consensus) – require ncRNA-filtered FASTQ
    if [[ ! -s "$reads_dir/$ncrna_filtered_read" ]]; then
        echo "ERROR: ncRNA-filtered FASTQ not created or empty: $reads_dir/$ncrna_filtered_read (sample $sample_id)" >&2
        exit 1
    fi

    runMapping_sRNA "$inpt3"

    # BEFORE run 4 (genome) – require TEcons-filtered FASTQ
    if [[ ! -s "$reads_dir/$tecon_filtered_read" ]]; then
        echo "ERROR: TE consensus–filtered FASTQ not created or empty: $reads_dir/$tecon_filtered_read (sample $sample_id)" >&2
        exit 1
    fi

    runMapping_sRNA "$inpt4"

done

