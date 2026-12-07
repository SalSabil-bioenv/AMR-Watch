#!/usr/bin/env bash
set -euo pipefail

THREADS=4
METADATA="data/metadata/sample_list.tsv"
OUTDIR="data/raw"
TMPDIR="/mnt/d/AMR-Watch/.tmp"
mkdir -p "$OUTDIR" "$TMPDIR"

tail -n +2 "$METADATA" | cut -f1 | tr -d '\r' | while read -r acc; do
    [[ -z "$acc" ]] && continue
    if [[ -s "$OUTDIR/${acc}_1.fastq.gz" && -s "$OUTDIR/${acc}_2.fastq.gz" ]]; then
        echo "SKIP: $acc already exists"
        continue
    fi

    echo "--- [$(date +%H:%M:%S)] Fetching $acc ---"
    prefetch "$acc" --output-directory "$TMPDIR" --max-size 2G
    fasterq-dump "$TMPDIR/$acc/$acc.sra" \
        --outdir "$OUTDIR" \
        --temp "$TMPDIR" \
        --threads "$THREADS" \
        --mem 1500MB \
        --split-files \
        --skip-technical

    pigz -p "$THREADS" -f "$OUTDIR/${acc}_1.fastq" "$OUTDIR/${acc}_2.fastq"
    rm -rf "$TMPDIR/$acc"
    echo "OK: $acc compressed and .sra cache purged"
done

ls -lh "$OUTDIR"
