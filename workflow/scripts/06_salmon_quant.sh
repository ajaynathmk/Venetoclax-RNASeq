#!/usr/bin/env bash
# 06_salmon_quant.sh - quantify one sample (one or more runs/lanes) with Salmon
# Usage: bash workflow/scripts/06_salmon_quant.sh SAMPLE RUNS [index] [trim_dir] [out_dir] [threads]
#   RUNS: comma-separated run accessions of the sample; lanes are quantified together
set -euo pipefail

SAMPLE=${1:?usage: 06_salmon_quant.sh SAMPLE RUNS [index] [trim_dir] [out_dir] [threads]}
RUNS=${2:?usage: 06_salmon_quant.sh SAMPLE RUNS [index] [trim_dir] [out_dir] [threads]}
INDEX=${3:-resources/gencode_v46/salmon_index_nodecoy}
TRIMDIR=${4:-results/trimmed}
OUTDIR=${5:-results/quant}
THREADS=${6:-4}

[[ -f "$INDEX/.complete" ]] || { echo "ERROR: index not complete: $INDEX" >&2; exit 1; }

FINAL=$OUTDIR/$SAMPLE
if [[ -s "$FINAL/quant.sf" ]]; then
    echo "skip (already quantified): $SAMPLE"
    exit 0
fi

R1=()
R2=()
IFS=',' read -ra RUNLIST <<< "$RUNS"
for run in "${RUNLIST[@]}"; do
    f1=$TRIMDIR/${run}_1.trim.fastq.gz
    f2=$TRIMDIR/${run}_2.trim.fastq.gz
    [[ -s "$f1" && -s "$f2" ]] || { echo "ERROR: trimmed FASTQ missing for $run in $TRIMDIR" >&2; exit 1; }
    R1+=("$f1")
    R2+=("$f2")
done

# quantify into a temporary folder; it becomes the final one only if Salmon succeeds
tmp=$FINAL.tmp
rm -rf "$tmp"
mkdir -p "$OUTDIR"
salmon quant -i "$INDEX" -l A -1 "${R1[@]}" -2 "${R2[@]}" \
    --validateMappings --seqBias --gcBias -p "$THREADS" -o "$tmp"

[[ -s "$tmp/quant.sf" ]] || { echo "ERROR: no quant.sf produced for $SAMPLE" >&2; exit 1; }
rm -rf "$FINAL"
mv "$tmp" "$FINAL"

# sanity report: library type and mapping rate
rate=$(grep -o '"percent_mapped": *[0-9.]*' "$FINAL/aux_info/meta_info.json" | grep -o '[0-9.]*$' || echo NA)
lib=$(grep -o '"expected_format": *"[A-Z]*"' "$FINAL/lib_format_counts.json" | cut -d'"' -f4 || echo NA)
echo "ok: $SAMPLE  library=$lib  mapped=${rate}%"
if [[ "$rate" != NA ]] && awk -v r="$rate" 'BEGIN { exit !(r < 60) }'; then
    echo "WARNING: mapping rate below 60% for $SAMPLE" >&2
fi




