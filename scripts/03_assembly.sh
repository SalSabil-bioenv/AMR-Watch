#!/usr/bin/env bash
set -euo pipefail

THREADS=4
MEM_GB=3
TRIM="data/trimmed"
ASM="data/assemblies"
TMPDIR="/mnt/d/AMR-Watch/.tmp/spades_tmp"

export TMPDIR
mkdir -p "$ASM" "$TMPDIR"

tail -n +2 data/metadata/sample_list.tsv | cut -f1 | tr -d '\r' | while read -r acc; do
    [[ -z "$acc" ]] && continue

    # Resume-safe: skip isolates that already produced final contigs
    if [[ -s "$ASM/${acc}_contigs.fasta" ]]; then
        echo "SKIP: $acc already assembled"
        continue
    fi

    R1="$TRIM/${acc}_1P.fastq.gz"
    R2="$TRIM/${acc}_2P.fastq.gz"

    if [[ ! -s "$R1" || ! -s "$R2" ]]; then
        echo "ERROR: Missing trimmed paired reads for $acc" >&2
        exit 1
    fi

    # Clean any partial run left by an earlier power outage
    rm -rf "$ASM/$acc" "$TMPDIR/${acc}_work"

    # Normalize depth to ~55-60x for a ~5.5 Mb K. pneumoniae genome
    if [[ "$acc" == SRR338* ]]; then
        MAX_PAIRS=1100000
    else
        MAX_PAIRS=1350000
    fi

    SUB1="$TMPDIR/${acc}_1P_sub.fastq.gz"
    SUB2="$TMPDIR/${acc}_2P_sub.fastq.gz"

    echo "--- [$(date +%H:%M:%S)] Subsampling $acc (cap: $MAX_PAIRS pairs) ---"
    seqtk sample -s100 "$R1" "$MAX_PAIRS" | pigz -p "$THREADS" > "$SUB1"
    seqtk sample -s100 "$R2" "$MAX_PAIRS" | pigz -p "$THREADS" > "$SUB2"

    echo "--- [$(date +%H:%M:%S)] Assembling $acc with SPAdes --isolate (-m ${MEM_GB}G) ---"
    spades.py \
        -1 "$SUB1" \
        -2 "$SUB2" \
        -o "$ASM/$acc" \
        -t "$THREADS" \
        -m "$MEM_GB" \
        --isolate \
        -k 21,33,55,77,99 \
        --tmp-dir "$TMPDIR/${acc}_work"

    cp "$ASM/$acc/contigs.fasta" "$ASM/${acc}_contigs.fasta"

    # Immediately purge heavy intermediate de Bruijn graphs and subsampled temp files
    rm -rf "$SUB1" "$SUB2" "$TMPDIR/${acc}_work" \
           "$ASM/$acc"/K21 "$ASM/$acc"/K33 "$ASM/$acc"/K55 \
           "$ASM/$acc"/K77 "$ASM/$acc"/K99 "$ASM/$acc"/misc "$ASM/$acc"/tmp

    echo "OK: $acc assembly complete -> $ASM/${acc}_contigs.fasta"
done

echo "=== All SPAdes assemblies complete ==="
ls -lh "$ASM"/*_contigs.fasta