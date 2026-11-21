#!/usr/bin/env bash
# 01_download_reference.sh - download GENCODE human reference files
# Usage: bash workflow/scripts/01_download_reference.sh [release] [outdir]
# Default: release 46 (GRCh38.p14, same gene set as Ensembl 112) -> resources/gencode_v46
set -euo pipefail

RELEASE=${1:-46}
OUTDIR=${2:-resources/gencode_v${RELEASE}}
BASE=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${RELEASE}

GTF=gencode.v${RELEASE}.annotation.gtf.gz        # comprehensive annotation, reference chromosomes only
FA=gencode.v${RELEASE}.transcripts.fa.gz         # transcript sequences (region label: ALL)
GENOME=GRCh38.primary_assembly.genome.fa.gz      # genome, used later for Salmon decoys

mkdir -p "$OUTDIR"

fetch() {
    local f=$1
    if [[ -s "$OUTDIR/$f" ]] && gzip -t "$OUTDIR/$f" 2>/dev/null; then
        echo "skip (already complete): $f"
        return
    fi
    echo "downloading: $f"
    wget -c -q --show-progress -P "$OUTDIR" "$BASE/$f"
    gzip -t "$OUTDIR/$f"
}

fetch "$GTF"
fetch "$FA"
fetch "$GENOME"

# --- sanity checks: does the transcript FASTA match the GTF? ---
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

zcat "$OUTDIR/$GTF" | awk -F'\t' '$3=="transcript" {
    match($9,/transcript_id "[^"]+"/); print substr($9,RSTART+15,RLENGTH-16) }' \
    | LC_ALL=C sort -u > "$tmp/gtf_ids.txt"

zcat "$OUTDIR/$FA" | awk '/^>/ { sub(/^>/,""); split($0,a,"|"); print a[1] }' \
    | LC_ALL=C sort -u > "$tmp/fa_ids.txt"

echo "GTF transcripts           : $(wc -l < "$tmp/gtf_ids.txt")"
echo "FASTA transcripts         : $(wc -l < "$tmp/fa_ids.txt")"
echo "in FASTA, not in GTF      : $(LC_ALL=C comm -13 "$tmp/gtf_ids.txt" "$tmp/fa_ids.txt" | wc -l)"
echo "in GTF, not in FASTA      : $(LC_ALL=C comm -23 "$tmp/gtf_ids.txt" "$tmp/fa_ids.txt" | wc -l)"
echo "done: $OUTDIR"