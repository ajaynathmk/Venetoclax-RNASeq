#!/usr/bin/env bash
# Download the ENA run table for a project and build the sample sheet
# (DMSO and venetoclax samples only).
# Usage: bash workflow/scripts/00_make_sample_sheet.sh [project] [raw_tsv] [samples_csv]
set -euo pipefail

PROJECT="${1:-PRJNA679952}"
RAW="${2:-metadata/ena_raw.tsv}"
OUT="${3:-config/samples.csv}"

mkdir -p "$(dirname "$RAW")" "$(dirname "$OUT")"

# 1. ENA run table: one row per sequencing run
if [[ -s "$RAW" ]]; then
    echo "[skip] $RAW already present"
else
    echo "[download] ENA filereport for $PROJECT"
    curl -sf "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${PROJECT}&result=read_run&fields=run_accession,sample_accession,experiment_title,library_layout,instrument_model,read_count,fastq_bytes,fastq_ftp&format=tsv" -o "$RAW"
fi

# 2. Keep only the DMSO and Venetoclax samples and write the sample sheet
echo "sample,run,cell_line,treatment,replicate" > "$OUT"
awk -F'\t' 'BEGIN{OFS=","} NR>1 && $3 ~ /_(DMSO|Ven)_[12] Homo/ {
    split($3, a, " "); name = a[6]; split(name, p, "_");
    t = (p[2] == "Ven") ? "Venetoclax" : "DMSO";
    print name, $1, p[1], t, p[3] }' "$RAW" | sort -t, -k1,1 -k2,2 >> "$OUT"

# 3. Sanity checks
n_rows=$(( $(wc -l < "$OUT") - 1 ))
n_samples=$(cut -d, -f1 "$OUT" | tail -n +2 | sort -u | wc -l)
echo "rows: $n_rows (expected 24), samples: $n_samples (expected 12)"
[[ "$n_rows" -eq 24 && "$n_samples" -eq 12 ]] || { echo "ERROR: unexpected counts" >&2; exit 1; }
echo "[ok] wrote $OUT"
