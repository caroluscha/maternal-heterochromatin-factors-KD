#!/bin/bash
# Mapped read counts (target vs spike-in)
# Organized from: raw/piwi_chip/scripts/processing_data/get_mapped_reads_sbatch.sh
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
#Job name:
#SBATCH --job-name=mapped_reads
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account
#SBATCH --cpus-per-task=6
#SBATCH --time=100:00:00

set -euo pipefail

bam_dir=$(readlink -f ../processed/mapped)

### metadata file ###
meta_dir=$(readlink -f ../../reference/metadata)
chip_meta=piwi_metadata_chip.tsv
chip_meta_path="$meta_dir/$chip_meta"

tsv_dir="../processed/mapped/bam_stats"
mkdir -p "$tsv_dir"
out_tsv="$tsv_dir/mapped_reads.tsv"

readarray -t chip_ids < <(awk -F '\t' 'NR > 1 {print $1}' "$chip_meta_path")
readarray -t input_ids < <(awk -F '\t' 'NR > 1 {print $2}' "$chip_meta_path")

printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
  "Library_ID_ChIP" \
  "Library_ID_Input" \
  "total_reads_ChIP" \
  "total_reads_Input" \
  "target_reads_chip" \
  "spike_reads_chip" \
  "target_reads_input" \
  "spike_reads_input" \
  "pct_mapped_chip" \
  "pct_mapped_input" \
  "pct_target_of_mapped_chip" \
  "pct_spike_of_mapped_chip" \
  "pct_target_of_mapped_input" \
  "pct_spike_of_mapped_input" \
  > "${out_tsv}"

for j in ${!chip_ids[@]}
do
    chip_id=${chip_ids[$j]}
    input_id=${input_ids[$j]}

    ### sam and bam files ###
    #sams for reads mapping to hybrid genome
    chip_hybrid_sam=$(find "$bam_dir" -maxdepth 1 -type f \
    -name "${chip_id}_mappedto*hybrid*.sam" -printf "%p\n" )
    input_hybrid_sam=$(find "$bam_dir" -maxdepth 1 -type f \
    -name "${input_id}_mappedto*hybrid*.sam" -printf "%p\n" )

    #bams for reads mapping to target species genome
    chip_target_bam=$(find "$bam_dir" -maxdepth 1 -type f \
    -name "${chip_id}_mappedtodmel*sorted.bam" -printf "%p\n" )
    input_target_bam=$(find "$bam_dir" -maxdepth 1 -type f \
    -name "${input_id}_mappedtodmel*sorted.bam" -printf "%p\n" )

    #bams for reads mapping to spike in species genome
    chip_spike_bam=$(find "$bam_dir" -maxdepth 1 -type f \
    ! -name "*_mappedtodmel*" -name "${chip_id}_*sorted.bam" -printf "%p\n" )
    input_spike_bam=$(find "$bam_dir" -maxdepth 1 -type f \
    ! -name "*_mappedtodmel*" -name "${input_id}_*sorted.bam" -printf "%p\n")

    if [[ -z "$chip_hybrid_sam" || -z "$input_hybrid_sam" \
   || -z "$chip_target_bam" || -z "$input_target_bam" \
   || -z "$chip_spike_bam"  || -z "$input_spike_bam" ]]; then
    echo "ERROR: missing file(s) for pair $chip_id / $input_id" >&2
    exit 1
    fi

    echo "----------------------------------------------"
    echo "ChIP ID:   $chip_id"
    echo "Input ID:  $input_id"
    echo
    echo "  Hybrid SAM (ChIP):     $chip_hybrid_sam"
    echo "  Hybrid SAM (Input):    $input_hybrid_sam"
    echo
    echo "  Target BAM (ChIP):     $chip_target_bam"
    echo "  Target BAM (Input):    $input_target_bam"
    echo
    echo "  Spike BAM (ChIP):      $chip_spike_bam"
    echo "  Spike BAM (Input):     $input_spike_bam"
    echo "----------------------------------------------"

    ### get read counts
    total_reads_chip=$(samtools view -c -F 0x100 -F 0x800 "${chip_hybrid_sam}")
    total_reads_input=$(samtools view -c -F 0x100 -F 0x800 "${input_hybrid_sam}")

    target_reads_chip=$(samtools view -c -F 0x904 "${chip_target_bam}")
    target_reads_input=$(samtools view -c -F 0x904 "${input_target_bam}")

    spike_reads_chip=$(samtools view -c -F 0x904 "${chip_spike_bam}")
    spike_reads_input=$(samtools view -c -F 0x904 "${input_spike_bam}")

    mapped_chip=$(( target_reads_chip + spike_reads_chip ))
    mapped_input=$(( target_reads_input + spike_reads_input ))

    ###################### PERCENTAGE CALCULATIONS #####################
    # 1) Percent mapped = mapped / total
    pct_mapped_chip=$(awk -v m="${mapped_chip}" -v t="${total_reads_chip}" \
    'BEGIN{ if(t==0){print "NA"} else {printf "%.4f", (m/t)*100} }')

    pct_mapped_input=$(awk -v m="${mapped_input}" -v t="${total_reads_input}" \
    'BEGIN{ if(t==0){print "NA"} else {printf "%.4f", (m/t)*100} }')

    # 2) Target vs spike fractions among MAPPED reads
    pct_target_of_mapped_chip=$(awk -v tgt="${target_reads_chip}" -v m="${mapped_chip}" \
    'BEGIN{ if(m==0){print "NA"} else {printf "%.4f", (tgt/m)*100} }')

    pct_spike_of_mapped_chip=$(awk -v spk="${spike_reads_chip}" -v m="${mapped_chip}" \
    'BEGIN{ if(m==0){print "NA"} else {printf "%.4f", (spk/m)*100} }')

    pct_target_of_mapped_input=$(awk -v tgt="${target_reads_input}" -v m="${mapped_input}" \
    'BEGIN{ if(m==0){print "NA"} else {printf "%.4f", (tgt/m)*100} }')

    pct_spike_of_mapped_input=$(awk -v spk="${spike_reads_input}" -v m="${mapped_input}" \
    'BEGIN{ if(m==0){print "NA"} else {printf "%.4f", (spk/m)*100} }')

    printf "%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "${chip_id}" "${input_id}" \
    "${total_reads_chip}" "${total_reads_input}" \
    "${target_reads_chip}" "${spike_reads_chip}" \
    "${target_reads_input}" "${spike_reads_input}" \
    "${pct_mapped_chip}" "${pct_mapped_input}" \
    "${pct_target_of_mapped_chip}" "${pct_spike_of_mapped_chip}" \
    "${pct_target_of_mapped_input}" "${pct_spike_of_mapped_input}" \
    >> "${out_tsv}"

done

