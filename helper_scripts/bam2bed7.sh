#!/bin/bash
set -euo pipefail

usage() {
  cat <<'EOF'
bam2bed7.sh — Convert BAM alignments into BED7 with true sequence length
=======================================================================

Description:
  This script is designed for **short, single-end sequencing reads**
  (e.g. small RNA libraries such as miRNA, piRNA, siRNA). It converts
  a BAM file into a standardized BED7 format that downstream tools in
  your pipeline can consume consistently. The output includes the true
  read sequence length (not just alignment span), which is important
  for small RNA size distributions.

Output format (BED7):
  chrom   start   end   read_id   score   strand   seqlen
    - chrom  : reference name (BAM RNAME)
    - start  : 0-based alignment start
    - end    : start + seqlen (half-open BED coordinate)
    - read_id: QNAME from BAM
    - score  : MAPQ value (or 0 if unavailable)
    - strand : "+" or "-" from BAM FLAG
    - seqlen : length of read sequence (SAM column 10)

Options:
  -i, --in BAM        Input BAM file (required)
  -o, --out BED       Output BED file (required)

  -t, --threads N     Threads for samtools (default: $SLURM_CPUS_PER_TASK or 1)

  -m, --mode MODE     Mapping mode (default: primary)
                        primary   = mapped, primary alignments only
                                     (secondary + supplementary removed)
                        all       = include all reported alignments
                                     (primary + secondary + supplementary)

      --max-multi N   When --mode all, keep at most N alignments per read_id
                      (default: 0 = no cap, keep all)

  -h, --help          Show this help message

Notes:
  * Only mapped reads are output. Unmapped reads are ignored.
  * Output is **sorted by chrom,start** for efficient bedtools use.
  * Designed for short-read libraries where true sequence length
    (not alignment span) matters.
  * Multimapper handling can be tuned via --mode and --max-multi.

Examples:
  # Primary mapped reads only (default)
  bam2bed7.sh -i sample.sorted.bam -o sample.bed7

  # Include all multimappers
  bam2bed7.sh -i sample.sorted.bam -o sample.all.bed7 -m all

  # Include at most 3 multimappers per read
  bam2bed7.sh -i sample.sorted.bam -o sample.cap3.bed7 -m all --max-multi 3

  # Use 8 threads
  bam2bed7.sh -i sample.sorted.bam -o sample.bed7 -t 8
EOF
  exit 0
}

IN=""
OUT=""
MODE="primary"
THREADS="${SLURM_CPUS_PER_TASK:-1}"
MAX_MULTI=0

# Parse args
ARGS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    -i|--in) IN="${2:-}"; shift 2 ;;
    -o|--out) OUT="${2:-}"; shift 2 ;;
    -t|--threads) THREADS="${2:-}"; shift 2 ;;
    -m|--mode) MODE="${2:-}"; shift 2 ;;
    --max-multi) MAX_MULTI="${2:-}"; shift 2 ;;
    -h|--help) usage ;;
    --) shift; break ;;
    -* ) echo "ERROR: unknown option $1" >&2; usage ;;
    *  ) ARGS+=("$1"); shift ;;
  esac
done

# Validate
[[ -z "${IN}" || -z "${OUT}" ]] && { echo "ERROR: -i/--in and -o/--out are required." >&2; usage; }
[[ ! -f "$IN" ]] && { echo "ERROR: input not found: $IN" >&2; exit 1; }
[[ "$MODE" != "primary" && "$MODE" != "all" ]] && { echo "ERROR: --mode must be primary|all" >&2; exit 1; }
[[ "$THREADS" =~ ^[0-9]+$ ]] || { echo "ERROR: --threads must be integer" >&2; exit 1; }
[[ "$MAX_MULTI" =~ ^[0-9]+$ ]] || { echo "ERROR: --max-multi must be integer" >&2; exit 1; }

# samtools filters: mapped only; drop secondary+supp unless mode=all
SAM_FLAGS=(-F 4)
if [[ "$MODE" == "primary" ]]; then
  SAM_FLAGS+=(-F 0x900)
fi

echo "bam2bed7: converting $IN → $OUT"
echo "  mode=$MODE threads=$THREADS max_multi=$MAX_MULTI"

# Mode: all with max_multi cap
if [[ "$MODE" == "all" && "$MAX_MULTI" -gt 0 ]]; then
  samtools view -@ "$THREADS" -h "${SAM_FLAGS[@]}" "$IN" \
  | awk -v OFS="\t" -v CAP="$MAX_MULTI" '
      $1 ~ /^@/ { next }          # skip headers
      $3 == "*" { next }          # skip unmapped (safety)
      {
        qn=$1
        if (++seen[qn] > CAP) next
        chr=$3; start=$4-1; if(start<0) start=0
        len=length($10); end=start+len
        mapq=$5
        flag=$2+0
        if (int(flag/16)%2) strand="-"; else strand="+"
        print chr, start, end, qn, mapq, strand, len
      }' \
  | LC_ALL=C sort -k1,1 -k2,2n > "$OUT"
else
  samtools view -@ "$THREADS" -h "${SAM_FLAGS[@]}" "$IN" \
  | awk -v OFS="\t" '
      $1 ~ /^@/ { next }
      $3 == "*" { next }
      {
        chr=$3; start=$4-1; if(start<0) start=0
        len=length($10); end=start+len
        mapq=$5
        flag=$2+0
        if (int(flag/16)%2) strand="-"; else strand="+"
        print chr, start, end, $1, mapq, strand, len
      }' \
  | LC_ALL=C sort -k1,1 -k2,2n > "$OUT"
fi

echo "Wrote: $OUT"
