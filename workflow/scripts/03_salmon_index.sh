#!/usr/bin/env bash
# 03_salmon_index.sh - build the Salmon index from the GENCODE reference
# Usage: bash workflow/scripts/03_salmon_index.sh [refdir] [mode] [threads]
#   mode: decoy   = transcripts + genome as decoy (recommended, needs >14 GB RAM+swap)
#         nodecoy = transcripts only (small, fast)
set -euo pipefail

REFDIR=${1:-resources/gencode_v46}
MODE=${2:-decoy}
THREADS=${3:-4}
FA=$REFDIR/gencode.v46.transcripts.fa.gz
GENOME=$REFDIR/GRCh38.primary_assembly.genome.fa.gz

case "$MODE" in
    decoy)   IDX=$REFDIR/salmon_index ;;
    nodecoy) IDX=$REFDIR/salmon_index_nodecoy ;;
    *) echo "mode must be decoy or nodecoy" >&2; exit 1 ;;
esac

# a finished index carries a marker; a folder without it is a partial build
if [[ -f "$IDX/.complete" ]]; then
    echo "skip (index already complete): $IDX"
    exit 0
fi
rm -rf "$IDX"

if [[ "$MODE" == "decoy" ]]; then
    [[ -s "$REFDIR/decoys.txt" ]] || \
        zcat "$GENOME" | grep '^>' | cut -d' ' -f1 | sed 's/^>//' > "$REFDIR/decoys.txt"
    [[ -s "$REFDIR/gentrome.fa.gz" ]] || cat "$FA" "$GENOME" > "$REFDIR/gentrome.fa.gz"
    salmon index -t "$REFDIR/gentrome.fa.gz" -d "$REFDIR/decoys.txt" \
        -i "$IDX" -p "$THREADS" --gencode -k 31
else
    salmon index -t "$FA" -i "$IDX" -p "$THREADS" --gencode -k 31
fi

touch "$IDX/.complete"
echo "ok: $IDX"
