#!/bin/bash
# bowtie indexes for the small RNA mapping chain (small RNA 02)
# STATUS: reviewed (Dec 30, 2026)
#SBATCH --job-name=bowtie_index
##SBATCH --partition=          # Uncomment and add partition
##SBATCH --account=            # Uncomment and add account

# Run from reference/scripts/setup/
# Index prefix = the FASTA path itself, which is what small RNA 02 looks for (<fasta>.1.ebwt or .1.ebwtl)
# Input:  ../../annotations/dmel_mature_DNA.fasta (miRNA), dmel-all-ncRNA-r6.54_nomiRNA.fasta (ncRNA),
#         dmel_transposon_sequence_set.fasta (TE consensus); ../../genomes/dmel-all-chromosome-r6.61.fasta
# Output: <fasta>.*.ebwt next to each FASTA

set -euo pipefail

fastas=(
    ../../annotations/dmel_mature_DNA.fasta
    ../../annotations/dmel-all-ncRNA-r6.54_nomiRNA.fasta
    ../../annotations/dmel_transposon_sequence_set.fasta
    ../../genomes/dmel-all-chromosome-r6.61.fasta
)

for fasta in "${fastas[@]}"; do
    if [[ ! -f "$fasta" ]]; then echo "ERROR: missing $fasta" >&2; exit 1; fi
    if [[ -s "${fasta}.1.ebwt" || -s "${fasta}.1.ebwtl" ]]; then echo "[skip] index exists: $fasta"; continue; fi
    echo "bowtie-build $fasta"
    bowtie-build --threads "${SLURM_CPUS_PER_TASK:-4}" "$fasta" "$fasta"
done
echo "bowtie indexes made!"
