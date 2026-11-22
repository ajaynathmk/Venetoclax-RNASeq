#!/usr/bin/env bash
# 04_fetch_fastq.sh - download one run's paired FASTQ files from ENA
# Usage: bash workflow/scripts/04_fetch_fastq.sh RUN [outdir] [n_pairs] [ena_tsv]
#   n_pairs: keep only the first n_pairs read pairs (for tests); default = full files
set -euo pipefail

RUN=${1:?usage: 04_fetch_fastq.sh RUN [outdir] [n_pairs] [ena_tsv]}
OUTDIR=${2:-data/raw}
NPAIRS=${3:-}
TSV=${4:-metadata/ena_raw.tsv}

urls=$(awk -F'\t' -v r="$RUN" '$1==r {print $8}' "$TSV")
[[ -n "$urls" ]] || { echo "ERROR: $RUN not found in $TSV" >&2; exit 1; }
u1=${urls%%;*}
u2=${urls##*;}
mkdir -p "$OUTDIR"

fetch_one() {
    local url=$1 dest=$2 tmp="$2.part"
    if [[ -s "$dest" ]] && gzip -t "$dest" 2>/dev/null; then
        echo "skip (already complete): $dest"
        return
    fi
    if [[ -n "$NPAIRS" ]]; then
        # head closes the pipe early, so the upstream commands report an error: expected
        curl -sf "https://$url" | zcat | head -n $((NPAIRS * 4)) | gzip > "$tmp" || true
        lines=$(zcat "$tmp" | wc -l)
        [[ "$lines" -eq $((NPAIRS * 4)) ]] || { echo "ERROR: $dest has $lines lines" >&2; rm -f "$tmp"; exit 1; }
    else
        # full download: retry network drops, and redo from scratch if the file is corrupt
        local attempt
        for attempt in 1 2 3; do
            wget -c -q --show-progress --tries=20 --retry-connrefused \
                 --waitretry=10 --timeout=60 -O "$tmp" "https://$url" || true
            if gzip -t "$tmp" 2>/dev/null; then break; fi
            echo "WARN: $dest failed the integrity check (attempt $attempt/3), downloading again" >&2
            rm -f "$tmp"
        done
    fi
    gzip -t "$tmp"      # after 3 failed attempts this stops the script with an error
    mv "$tmp" "$dest"
    echo "ok: $dest"
}

fetch_one "$u1" "$OUTDIR/${RUN}_1.fastq.gz"
fetch_one "$u2" "$OUTDIR/${RUN}_2.fastq.gz"