#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<EOF
Usage: $(basename "$0") -i <input.bed|input.bam> -o <output.txt> [-m MIN] [-M MAX] [-t THREADS]

Compute read-length histogram from an uncompressed BED or BAM.
- BED7+: use column 7 as read length
- BED3–6: use chromEnd - chromStart
- BAM:   use SEQ length (samtools required)

Options:
  -i FILE     Input file (.bed or .bam) 
  -o FILE     Output histogram file (two columns: length<TAB>count)
  -m MIN      Minimum length to report (default: 18)
  -M MAX      Maximum length to report (default: 50)
  -t THREADS  Threads for samtools (BAM only; default: 1)
  -h          Show this help
EOF
}

# Defaults
MIN=18
MAX=50
THREADS=1
IN=""
OUT=""

while getopts ":i:o:m:M:t:h" opt; do
  case $opt in
    i) IN="$OPTARG" ;;
    o) OUT="$OPTARG" ;;
    m) MIN="$OPTARG" ;;
    M) MAX="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    h) usage; exit 0 ;;
    \?) echo "Error: Invalid option -$OPTARG" >&2; usage; exit 1 ;;
    :)  echo "Error: Option -$OPTARG requires an argument." >&2; usage; exit 1 ;;
  esac
done

if [[ -z "${IN}" || -z "${OUT}" ]]; then
  echo "Error: -i and -o are required." >&2
  usage
  exit 1
fi

# Reject compressed inputs explicitly (REMOVED GZ SUPPORT)
if [[ "${IN}" =~ \.gz$ ]]; then
  echo "Error: .gz inputs are not supported. Provide an uncompressed .bed or .bam." >&2
  exit 1
fi

# Sanity checks
if [[ "${MIN}" =~ ^[0-9]+$ ]] && [[ "${MAX}" =~ ^[0-9]+$ ]]; then
  if (( MIN > MAX )); then
    echo "Error: MIN (${MIN}) > MAX (${MAX})." >&2
    exit 1
  fi
else
  echo "Error: MIN and MAX must be integers." >&2
  exit 1
fi

ext="${IN##*.}"

# Function: print histogram from lengths on stdin, one length per line
emit_hist() {
  awk -v s="${MIN}" -v e="${MAX}" '
    BEGIN { for (i=s; i<=e; i++) a[i]=0 }
    { if ($1 ~ /^[0-9]+$/) { if ($1>=s && $1<=e) a[$1]++ } }
    END { for (i=s; i<=e; i++) print i, a[i] }
  ' > "${OUT}"
  echo "finished emit hist"
}

if [[ "${ext}" == "bam" ]]; then
  # BAM path: require samtools
  if ! command -v samtools >/dev/null 2>&1; then
    echo "Error: samtools not found in PATH (required for BAM input)." >&2
    exit 1
  fi
  # Stream SEQ lengths (column 10) to histogram
  samtools view -@ "${THREADS}" -F 0x4 "${IN}" \
    | awk '{ print length($10) }' \
    | emit_hist
else


  # Detect whether we have >= 7 columns on the first non-comment/non-empty line
  has7=$(
  awk '
    /^[[:space:]]*($|#)/ { next }                 # skip blanks/comments
    {
      tok = (NF>=7)? $7 : "";
      if (tok=="" || tok==".") { blanks++ }      # allow blanks / dots
      else if (tok ~ /^[0-9]+$/) { ints++ }      # must be all digits
      else { nonints++ }                          # any other token => fail
      checked++;
      if (checked >= 1000) exit                   # cap work for huge files
    }
    END {
      # Rule: if we saw at least one integer and zero non-integers, OK.
      # (All-nonexistent/blank -> 0; mixed with any non-int -> 0)
      if (ints > 0 && nonints == 0) print 1; else print 0;
    }
  ' "${IN}")
  
  if [[ "${has7}" == "1" ]]; then
    # Use column 7 as read length
    echo "using read length on 7th column"
    cat "${IN}" \
      | awk ' /^[[:space:]]*($|#)/{next} {print $7} ' \
      | emit_hist
  else
    # Use chromEnd - chromStart
    echo "using coordinates in bed file"
    cat "${IN}" \
      | awk ' /^[[:space:]]*($|#)/{next} { if (NF>=3) print ($3-$2) } ' \
      | emit_hist
  fi
fi

# Done
