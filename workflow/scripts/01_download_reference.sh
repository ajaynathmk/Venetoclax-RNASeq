#!/usr/bin/env bash
# Download the Ensembl reference files used by the pipeline.
# Usage: bash workflow/scripts/01_download_reference.sh [release] [outdir]
set -euo pipefail

RELEASE="${1:-112}"
OUTDIR="${2:-resources}"
BASE="https://ftp.ensembl.org/pub/release-${RELEASE}"

CDNA="Homo_sapiens.GRCh38.cdna.all.fa.gz"
NCRNA="Homo_sapiens.GRCh38.ncrna.fa.gz"
GTF="Homo_sapiens.GRCh38.${RELEASE}.gtf.gz"

mkdir -p "$OUTDIR"

fetch () {            # fetch <url> <file>
    local url="$1" file="$OUTDIR/$2"
    if [[ -s "$file" ]] && gzip -t "$file" 2>/dev/null; then
        echo "[skip] $file already present and valid"
    else
        echo "[download] $url"
        wget -c -q --show-progress -O "$file" "$url"
        gzip -t "$file"
        echo "[ok] $file"
    fi
}

fetch "$BASE/fasta/homo_sapiens/cdna/$CDNA" "$CDNA"
fetch "$BASE/fasta/homo_sapiens/ncrna/$NCRNA" "$NCRNA"
fetch "$BASE/gtf/homo_sapiens/$GTF"         "$GTF"

ls -lh "$OUTDIR"
