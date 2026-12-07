#!/usr/bin/env bash
set -euo pipefail

THREADS=4
RAW="data/raw"
TRIM="data/trimmed"
TMPDIR="/mnt/d/AMR-Watch/.tmp"
PRE_QC="results/fastqc/pre_trim"
POST_QC="results/fastqc/post_trim"

export TMPDIR
export _JAVA_OPTIONS="-Xmx2G"

mkdir -p "$TRIM" "$TMPDIR" "$PRE_QC" "$POST_QC"

echo "=== [1/4] Pre-trim FastQC + MultiQC ==="
fastqc "$RAW"/*.fastq.gz \
    --outdir "$PRE_QC" \
    -d "$TMPDIR" \
    -t "$THREADS" \
    --memory 512 \
    -q

multiqc "$PRE_QC" -o "$PRE_QC/multiqc_report" --force
echo "OK: Pre-trim MultiQC -> $PRE_QC/multiqc_report/multiqc_report.html"

echo "=== [2/4] Building combined Illumina PE adapter FASTA (TruSeq3 + NexteraPE) ==="
ADAPTER_DIR=$(find "$CONDA_PREFIX/share" -type d -name "adapters" | head -n 1)
COMBINED_ADAPTERS="$TMPDIR/illumina_adapters.fa"

if [[ -z "$ADAPTER_DIR" ]]; then
    echo "ERROR: Trimmomatic adapters directory not found under $CONDA_PREFIX/share" >&2
    exit 1
fi

cat "$ADAPTER_DIR/TruSeq3-PE-2.fa" "$ADAPTER_DIR/NexteraPE-PE.fa" > "$COMBINED_ADAPTERS"
echo "OK: Loaded $(grep -c '^>' "$COMBINED_ADAPTERS") adapter sequences from $ADAPTER_DIR"

echo "=== [3/4] Running Trimmomatic PE ==="
tail -n +2 data/metadata/sample_list.tsv | cut -f1 | tr -d '\r' | while read -r acc; do
    [[ -z "$acc" ]] && continue
    if [[ -s "$TRIM/${acc}_1P.fastq.gz" && -s "$TRIM/${acc}_2P.fastq.gz" ]]; then
        echo "SKIP: $acc already trimmed"
        continue
    fi

    echo "--- [$(date +%H:%M:%S)] Trimming $acc ---"
    trimmomatic PE \
        -threads "$THREADS" \
        -phred33 \
        "$RAW/${acc}_1.fastq.gz" "$RAW/${acc}_2.fastq.gz" \
        "$TRIM/${acc}_1P.fastq.gz" "$TRIM/${acc}_1U.fastq.gz" \
        "$TRIM/${acc}_2P.fastq.gz" "$TRIM/${acc}_2U.fastq.gz" \
        "ILLUMINACLIP:${COMBINED_ADAPTERS}:2:30:10:8:keepBothReads" \
        LEADING:10 \
        TRAILING:10 \
        SLIDINGWINDOW:4:20 \
        MINLEN:50 \
        2> "$TRIM/${acc}_trimmomatic.log"

    rm -f "$TRIM/${acc}_1U.fastq.gz" "$TRIM/${acc}_2U.fastq.gz"
    echo "OK: $acc trimmed"
done

echo "=== [4/4] Post-trim FastQC + MultiQC ==="
fastqc "$TRIM"/*P.fastq.gz \
    --outdir "$POST_QC" \
    -d "$TMPDIR" \
    -t "$THREADS" \
    --memory 512 \
    -q

multiqc "$POST_QC" -o "$POST_QC/multiqc_report" --force
echo "OK: Post-trim MultiQC -> $POST_QC/multiqc_report/multiqc_report.html"