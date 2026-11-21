#!/usr/bin/env bash
# 02_make_tx2gene.sh - build a transcript-to-gene table from a GENCODE GTF
# Usage: bash workflow/scripts/02_make_tx2gene.sh [gtf] [out_tsv]
set -euo pipefail

GTF=${1:-resources/gencode_v46/gencode.v46.annotation.gtf.gz}
OUT=${2:-resources/gencode_v46/tx2gene.tsv}

if [[ -s "$OUT" ]]; then
    echo "skip (already exists): $OUT"
else
    tmp="$OUT.tmp"
    { printf 'transcript_id\tgene_id\tgene_name\tgene_type\n'
      zcat "$GTF" | awk -F'\t' '$3=="transcript" {
        match($9,/gene_id "[^"]+"/);       g=substr($9,RSTART+9,RLENGTH-10)
        match($9,/transcript_id "[^"]+"/); t=substr($9,RSTART+15,RLENGTH-16)
        n=g; if (match($9,/gene_name "[^"]+"/)) n=substr($9,RSTART+11,RLENGTH-12)
        b="NA"; if (match($9,/gene_type "[^"]+"/)) b=substr($9,RSTART+11,RLENGTH-12)
        print t "\t" g "\t" n "\t" b }'
    } > "$tmp"
    mv "$tmp" "$OUT"
fi

# --- sanity checks ---
n_gtf=$(zcat "$GTF" | awk -F'\t' '$3=="transcript"' | wc -l)
n_out=$(( $(wc -l < "$OUT") - 1 ))
[[ "$n_gtf" -eq "$n_out" ]] || { echo "ERROR: GTF has $n_gtf transcripts, table has $n_out" >&2; exit 1; }

dups=$(tail -n +2 "$OUT" | cut -f1 | sort | uniq -d | wc -l)
[[ "$dups" -eq 0 ]] || { echo "ERROR: $dups duplicated transcript IDs" >&2; exit 1; }

empty=$(awk -F'\t' 'NR>1 && ($1=="" || $2=="")' "$OUT" | wc -l)
[[ "$empty" -eq 0 ]] || { echo "ERROR: $empty rows with empty transcript or gene ID" >&2; exit 1; }

echo "transcripts: $n_out"
echo "genes:       $(tail -n +2 "$OUT" | cut -f2 | sort -u | wc -l)"
echo "ok: $OUT"