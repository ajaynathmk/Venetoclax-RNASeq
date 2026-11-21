#!/usr/bin/env bash
# 05_qc_trim.sh - FastQC (raw), fastp trimming, FastQC (trimmed) for one run
# Usage: bash workflow/scripts/05_qc_trim.sh RUN [fastq_dir] [out_dir] [threads]
set -euo pipefail

RUN=${1:?usage: 05_qc_trim.sh RUN [fastq_dir] [out_dir] [threads]}
FQDIR=${2:-data/raw}
OUT=${3:-results}
THREADS=${4:-4}
ADAPTER=CTGTCTCTTATACACATCT    # Nextera transposase read-through adapter (seen in FastQC)

R1=$FQDIR/${RUN}_1.fastq.gz
R2=$FQDIR/${RUN}_2.fastq.gz
T1=$OUT/trimmed/${RUN}_1.trim.fastq.gz
T2=$OUT/trimmed/${RUN}_2.trim.fastq.gz
JSON=$OUT/fastp/${RUN}.fastp.json
HTML=$OUT/fastp/${RUN}.fastp.html

[[ -s "$R1" && -s "$R2" ]] || { echo "ERROR: missing input FASTQ for $RUN in $FQDIR" >&2; exit 1; }
mkdir -p "$OUT"/{trimmed,fastp,fastqc_raw,fastqc_trimmed}

# 1. FastQC on the raw reads
if [[ -s "$OUT/fastqc_raw/${RUN}_1_fastqc.html" && -s "$OUT/fastqc_raw/${RUN}_2_fastqc.html" ]]; then
    echo "skip (raw FastQC done): $RUN"
else
    fastqc -t 2 -o "$OUT/fastqc_raw" "$R1" "$R2"
fi

# 2. fastp: the JSON report is written last, so it marks a finished run
if [[ -s "$T1" && -s "$T2" && -s "$JSON" ]]; then
    echo "skip (trimming done): $RUN"
else
    fastp -i "$R1" -I "$R2" -o "$T1" -O "$T2" \
        --adapter_sequence "$ADAPTER" --adapter_sequence_r2 "$ADAPTER" \
        --length_required 36 --thread "$THREADS" -j "$JSON" -h "$HTML"
fi

# sanity check: both trimmed files must hold the same number of reads
n1=$(zcat "$T1" | wc -l)
n2=$(zcat "$T2" | wc -l)
[[ "$n1" -eq "$n2" ]] || { echo "ERROR: trimmed mates differ ($n1 vs $n2 lines)" >&2; exit 1; }

# 3. FastQC on the trimmed reads
if [[ -s "$OUT/fastqc_trimmed/${RUN}_1.trim_fastqc.html" && -s "$OUT/fastqc_trimmed/${RUN}_2.trim_fastqc.html" ]]; then
    echo "skip (trimmed FastQC done): $RUN"
else
    fastqc -t 2 -o "$OUT/fastqc_trimmed" "$T1" "$T2"
fi

echo "ok: $RUN ($((n1 / 4)) read pairs after trimming)"