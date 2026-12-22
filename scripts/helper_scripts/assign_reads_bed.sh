#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
assign_reads_bed.sh
-------------------
Assign reads from a BED6/7 file to one or more annotation BEDs.

What it does
- Takes a READS BED (BED6+). Pads to BED7 by appending "." if a 7th column is missing.
- For each annotation BED (BED6+), finds overlaps and writes one output:
    OUTDIR/OUTPREFIX.<label>.intersect.bed
  Each line contains:
    <all READ columns (>=7)>  <ANN_chr> <ANN_start> <ANN_end> <ANN_name> <ANN_score> <ANN_strand>
- Keeps ONLY the FIRST overlapping annotation PER READ within a category
  (i.e., “first overlap” is the first feature encountered in your annotation file).
- Modes:
  * nonhier (default): categories are independent; a read may appear in multiple category outputs
    (still only one line per category thanks to “first overlap only”).
  * hierarchical: categories are processed in the given order; once a read is assigned to an earlier
    category, it will NOT appear in later ones (exclusive by read ID).
- Also writes:
    OUTDIR/OUTPREFIX.unassigned.bed   # reads not assigned anywhere; EXACTLY BED7 (first 7 read fields)

Expectations / recommendations
- READS and each annotation must be BED6 or higher (>=6 tab-separated columns) on data rows.
- For reproducible “first overlap” behavior, it’s RECOMMENDED to pre-sort annotations by:
    sort -k1,1 -k2,2n -k3,3n
  (The script will still work if not sorted; “first” is then just file order.)
- Column 7 checks (on READS after padding/normalization):
  * Warn if any integer outside 15–60 is detected in the sample.
  * Error if >5% of integers fall outside 15–60 unless --allow-outside is given.
  * Warn if no integers are detected at all (col7 may not be read length).
  * Warn if ≥90% of col7 values are identical (degenerate; possibly untrimmed reads).

Usage:
  assign_reads_bed.sh \
    -i READS.bed \
    -a ANN1.bed [-a ANN2.bed ...] \
    -p OUTPREFIX \
    [--outdir DIR] \
    [--labels lbl1,lbl2,...] \
    [--mode nonhier|hierarchical] \
    [--allow-outside]

Options:
  -i FILE          Reads BED (BED6+)
  -a FILE          Annotation BED (repeatable; each must be BED6+)
  -p STR           Output prefix (base name for result files)
  --outdir DIR     Output directory (default: current working directory)
  --labels CSV     Labels for annotations (comma-separated). If omitted, defaults to the
                   annotation file's base name without the final extension.
  --mode STR       'nonhier' (default) or 'hierarchical'
  --allow-outside  Do not error if >5% of col7 integers fall outside 15–60 (emit warnings instead)
  -h, --help       Show this help

Examples:
  # Non-hierarchical (default): reads can be assigned to multiple categories
  assign_reads_bed.sh -i reads.bed -a TE.bed -a other.bed -p sample1

  # Hierarchical assignment
  assign_reads_bed.sh -i reads.bed -a TE.bed -a gene.bed -p sample1 --mode hierarchical

  # With custom labels and output directory
  assign_reads_bed.sh -i reads.bed -a TE.bed -a gene.bed -p sample1 \
    --labels TE,gene --outdir results/
EOF
}

# ---------- Args ----------
reads_in=""
declare -a annos=()
labels_csv=""
out_prefix=""
out_dir="."       # default: cwd
MODE="nonhier"    # default mode
ALLOW_OUTSIDE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    -i) reads_in="$2"; shift 2 ;;
    -a) annos+=("$2"); shift 2 ;;
    -p) out_prefix="$2"; shift 2 ;;
    --outdir) out_dir="$2"; shift 2 ;;
    --labels) labels_csv="$2"; shift 2 ;;
    --mode) MODE="$2"; shift 2 ;;
    --allow-outside) ALLOW_OUTSIDE=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown arg: $1" >&2; usage; exit 1 ;;
  esac
done

[[ -n "$reads_in" && -n "$out_prefix" && ${#annos[@]} -gt 0 ]] || { usage; exit 1; }
[[ "$MODE" == "nonhier" || "$MODE" == "hierarchical" ]] || { echo "[ERROR] --mode must be nonhier|hierarchical" >&2; exit 1; }

# Make output dir
mkdir -p "$out_dir"

# ---------- Labels ----------
declare -a labels=()
if [[ -n "$labels_csv" ]]; then
  IFS=',' read -r -a labels <<<"$labels_csv"
  [[ ${#labels[@]} -eq ${#annos[@]} ]] || { echo "[ERROR] --labels count != -a count" >&2; exit 1; }
else
  for f in "${annos[@]}"; do
    base="$(basename "$f")"
    labels+=("${base%.*}")
  done
fi

# ---------- Helpers ----------
require_bed6_plus() {
  local f="$1"
  awk '
    /^[[:space:]]*($|#)/{next}
    { if (NF<6) exit 2; else exit 0 }
    END{ if (NR==0) exit 3 }
  ' "$f" || {
    ec=$?
    if [[ $ec -eq 2 ]]; then
      echo "[ERROR] File requires BED6+ (found <6 fields): $f" >&2
    elif [[ $ec -eq 3 ]]; then
      echo "[ERROR] File has no data rows (only blank/comment): $f" >&2
    else
      echo "[ERROR] Could not validate file: $f" >&2
    fi
    exit 1
  }
}

# ---------- Validate inputs ----------
require_bed6_plus "$reads_in"
for f in "${annos[@]}"; do
  require_bed6_plus "$f"
done

# ---------- Normalize READS to have >=7 columns (pad '.' if needed) ----------
sanitized_bed="$(mktemp)"
trap 'rm -f "$sanitized_bed" "$tmp_ids" "${tmp_files[@]}"' EXIT

awk -v OFS="\t" '
  /^[[:space:]]*($|#)/{next}
  {
    if (NF < 7) {
      printf "%s", $1
      for (i=2;i<=NF;i++) printf OFS "%s", $i
      for (j=1;j<=7-NF;j++) printf OFS "."
      printf "\n"
    } else { print }
  }
' "$reads_in" > "$sanitized_bed"

# ---------- Column 7 checks (range + degeneracy, sample up to 100k) ----------
sample_n=100000
read -r c7_int c7_rng <<<"$(
  awk -v maxN="$sample_n" -v lmin=15 -v lmax=60 '
    function is_int(x){ return (x ~ /^[0-9]+$/) }
    BEGIN{n=0; i_cnt=0; i_rng=0}
    /^[[:space:]]*($|#)/{next}
    { if(n>=maxN) next; n++
      v=$7
      if (is_int(v)) {
        i_cnt++
        len=v+0
        if (len>=lmin && len<=lmax) i_rng++
      }
    }
    END{ printf "%d %d\n", i_cnt, i_rng }
  ' "$sanitized_bed"
)"

if (( c7_int == 0 )); then
  echo "[WARN] No integer values detected in column 7 (in sample); col7 may not be read length."
else
  outside=$(( c7_int - c7_rng ))
  if (( outside > 0 )); then
    echo "[WARN] Detected column 7 integers outside 15..60 (sample)."
  fi
  pct=$(awk -v a="$outside" -v b="$c7_int" 'BEGIN{ if(b>0) printf "%.2f", (100.0*a/b); else print "0"}')
  if (( $(echo "$pct > 5" | bc -l) )) && (( ALLOW_OUTSIDE == 0 )); then
    echo "[ERROR] >5% of col7 integers fall outside 15..60 in sample (${pct}%). Use --allow-outside to proceed." >&2
    exit 1
  fi
fi

# Degeneracy check (>=90% identical)
read -r mode_val mode_cnt <<<"$(
  awk -v maxN="$sample_n" '
    function is_int(x){ return (x ~ /^[0-9]+$/) }
    /^[[:space:]]*($|#)/{next}
    { if(n>=maxN) next; n++
      v=$7
      if (is_int(v)) {counts[v]++}
    }
    END{
      max=0; mode="NA"
      for (k in counts) if (counts[k]>max) {max=counts[k]; mode=k}
      printf "%s %d\n", mode, max
    }
  ' "$sanitized_bed"
)"
if [[ "$mode_val" != "NA" && $c7_int -gt 0 ]]; then
  deg_pct=$(awk -v m="$mode_cnt" -v n="$c7_int" 'BEGIN{ if(n>0) printf "%.2f", (100.0*m/n); else print "0"}')
  if (( $(echo "$deg_pct >= 90" | bc -l) )); then
    echo "[WARN] Column 7 highly degenerate (~${deg_pct}% = value $mode_val). Possibly untrimmed reads."
  fi
fi

# ---------- Assignment ----------
declare -a tmp_files=()
tmp_ids="$(mktemp)"; : > "$tmp_ids"   # assigned IDs in hierarchical mode

if [[ "$MODE" == "hierarchical" ]]; then
  echo "hierarchical assignments"
  for idx in "${!annos[@]}"; do
    label="${labels[$idx]}"
    anno="${annos[$idx]}"
    out_file="${out_dir}/${out_prefix}.${label}.intersect.bed"

    if [[ -s "$tmp_ids" ]]; then
      bedtools intersect -a "$sanitized_bed" -b <(cut -f1-6 "$anno") -wa -wb \
      | awk 'NR==FNR{seen[$1]=1; next} !($4 in seen)' "$tmp_ids" - \
      | awk '!printed[$4]++' > "$out_file"
    else
      bedtools intersect -a "$sanitized_bed" -b <(cut -f1-6 "$anno") -wa -wb \
      | awk '!printed[$4]++' > "$out_file"
    fi

    awk '{print $4}' "$out_file" | sort -u >> "$tmp_ids"
  done
else
    echo "independent assignments" 
    for idx in "${!annos[@]}"; do
        label="${labels[$idx]}"
        anno="${annos[$idx]}"
        out_file="${out_dir}/${out_prefix}.${label}.intersect.bed"
        
        bedtools intersect -a "$sanitized_bed" -b <(cut -f1-6 "$anno") -wa -wb \
      | awk ' !printed[$4]++ ' > "$out_file"
    done

  tmp_ids="$(mktemp)"
  for idx in "${!annos[@]}"; do
    label="${labels[$idx]}"
    awk '{print $4}' "${out_dir}/${out_prefix}.${label}.intersect.bed" | sort -u >> "$tmp_ids"
  done
fi

# ---------- Unassigned (EXACT BED7) ----------
sort -u -o "$tmp_ids" "$tmp_ids"
awk 'NR==FNR{a[$1]; next} !($4 in a)' "$tmp_ids" "$sanitized_bed" \
  | cut -f1-7 > "${out_dir}/${out_prefix}.unassigned.bed"
